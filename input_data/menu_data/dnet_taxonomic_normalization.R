#!/usr/bin/env Rscript
# =====================================================================
# D-net invertebrate table: taxonomic-resolution audit & normalization
# =====================================================================
# Goal: the Family column mixes taxonomic levels inconsistently across
# sites (e.g. Mengono lumps all mayflies as "Ephemeroptera" while other
# sites split them into Baetidae/Caenidae/...). Family-level similarity
# then treats these as non-overlapping taxa and inflates between-site
# dissimilarity. We normalize EACH higher-taxon group to the COARSEST
# resolution ANY site used for it ("roll each group down to its
# worst-sorted site"), group-by-group -- NOT everything to order.
# ---------------------------------------------------------------------

suppressPackageStartupMessages({library(vegan); library(readxl)})
options(width = 200, stringsAsFactors = FALSE)

# Source updated 2026-07-13 to the EB-confirmed workbook. It has ONE SHEET PER
# CREEK (Iboundji, Mengono, Apassa, Bambomo, Bale) and columns
# Site / Vial # / Order/Class / Family / Individual Count / ... The loader
# (STEP 1) flattens it into the same 7-column internal table the rest of this
# script already expects, so the auditable rule block below is unchanged.
SRC <- "input_data/menu_data/FINAL_inverts_ID_GABON.xlsx"
OUT <- "input_data/menu_data/dnet_normalized.csv"

## Toggle: exclude non-informative / unresolved records from similarity metrics?
EXCLUDE_UNRESOLVED_FROM_METRICS <- TRUE

# =====================================================================
# RULE BLOCK  (auditable & editable -- no magic inline gsub anywhere)
# =====================================================================

## ---- (A) Order/Class column spelling / normalization fixes ----------
order_spelling <- c(
  "Dipterla"        = "Diptera",
  "Ephemperoptera"  = "Ephemeroptera",
  "Coleoptera (?)"  = "Coleoptera",
  "Uknown"          = "Unknown",
  "Annelidae"       = "Annelida",
  "Arachnidae"      = "Arachnida",
  "Clitellata"      = "Annelida",     # Clitellata (leeches/worms) -> Annelida
  "unknown"         = "Unknown",      # normalize case so the whole non-informative group merges
  "Plectoptera"     = "Plecoptera"    # stonefly misspelling (Order cell), 2026-07 workbook
)

## ---- (B) Records where the Order/Class cell actually holds a family or
##          other token -> reassign to the correct order (+ family). -----
##   list: bad Order token -> c(order=<real order>, family=<family or NA>)
order_is_really <- list(
  "Bactidae"                              = c(order="Ephemeroptera", family="Baetidae"),
  "Ephemrellidae"                         = c(order="Ephemeroptera", family="Ephemrellidae"),
  "Polycentropedidae"                     = c(order="Trichoptera",   family="Polycentropedidae"),
  "Psychodidae Pupae"                     = c(order="Diptera",       family="__PUPAE__"),
  "unknown mayfly -metretopedidae(?)"     = c(order="Ephemeroptera", family="__UNRES__"),
  "Trombifidormes"                        = c(order="Hydracarina",   family="__MITE__"),
  "Hydrachnidae"                          = c(order="Hydracarina",   family="__MITE__"),
  "Hydracarina (suborder trombiditormes)" = c(order="Hydracarina",   family="__MITE__")
)

## ---- (C) Family column spelling fixes -------------------------------
family_spelling <- c(
  "Bactidae"          = "Baetidae",
  "Leptophlepiidae"   = "Leptophlebiidae",
  "Simulidae"         = "Simuliidae",
  "Cordulidae"        = "Corduliidae",
  "Polycentropedidae" = "Polycentropodidae",
  "Calopterygidadae"  = "Calopterygidae",   # obvious typo
  "Philoptamidae"     = "Philopotamidae"     # obvious typo
)

## ---- (D) Gattolliat correction: Ephemerellidae absent from the
##          Afrotropics; abundance implies Tricorythidae. Applied BEFORE
##          rollup, so the corrected family then rolls up with the other
##          mayflies wherever Ephemeroptera is coarsened. -----------------
gattolliat <- c(
  "Ephemerellidae" = "Tricorythidae",
  "Ephemrellidae"  = "Tricorythidae"
)

## ---- (E) Family labels that are actually ORDER/CLASS/SUBORDER-level ----
order_level_family <- c("Ephemeroptera","Odonata","Trichoptera","Diptera",
  "Coleoptera","Plecoptera","Hemiptera","Amphipoda","Annelida","Annelidae",
  "Hirudinea","Anisoptera","Zygoptera","Plectoptera","Plectoptera[sic]",
  "Megaloptera","Oligochaeta","Coleoptera (unknown beetle)","Mollusca",
  "Amphibia")

## ---- (F) NON-INFORMATIVE family labels (unresolved / not a taxon) ------
non_informative_family <- c("unknown","Unknown","?","","Partial Fragments",
  "Partial fragments","Diptera Pupae","pupa","Chronomidae Pupae",
  "Psychodidae Pupae","case","unknown beetle larve","Hydracarina",
  "Arachnida","__PUPAE__","__UNRES__","__MITE__",
  # added 2026-07 workbook: additional pupae / non-taxon labels
  "Pupae","Pupa (probably Diptera)","Terrestrial")

## ---- (G) Whole GROUPS (cleaned Order/Class) treated as NON-INFORMATIVE
##          and excluded from between-site similarity metrics -------------
non_informative_group <- c("Unknown","unknown","Partial Fragments",
  "Hydracarina","Arachnida","Amphibia","Lepidoptera")
#  Excluded from metrics: truly unidentifiable, mites (per task), the
#  non-invertebrate Amphibia, and terrestrial Lepidoptera (moths; D-net bycatch,
#  Family="Unknown" -- FLAGGED for review, toggle here if aquatic Lepidoptera are
#  intended to be retained). Real aquatic groups identified only to a coarse rank
#  (Annelida, Amphipoda, Mollusca, Decapoda, Megaloptera) are KEPT as coarse
#  NormTaxa -- their single-site occurrence is genuine signal, not a sorting artifact.

## ---- (H) Manual overrides for group target resolution (rarely needed).
##          Algorithm decides family-vs-order automatically (see step 5);
##          add "Order"="family" or "Order"="order" here to override. -----
group_target_override <- c()   # e.g. c("Odonata"="family")

## =====================================================================
## helper: trim + collapse internal whitespace
tr <- function(x){ x <- gsub(" "," ",x); x <- trimws(x); gsub("[[:space:]]+"," ",x) }

# =====================================================================
# STEP 1 -- Load, strip BOM, trim, coerce Count, drop bad rows
# =====================================================================
# ---- read the per-creek workbook and flatten to the 7-column internal table ----
# Sheet name -> creek (robust to the accented "Bale" sheet). The `Site` cell holds
# "<field name> (<locality code>)"; Bale carries no code, so its coordinate code
# 2019-026 is assigned by default (per site_coordinates.csv).
sheet_creek <- function(sh) {
  if (grepl("^Iboundji", sh)) return("Iboundji")
  if (grepl("^Mengono",  sh)) return("Mengono")
  if (grepl("^Apassa",   sh)) return("Apassa")
  if (grepl("^Bambomo",  sh)) return("Bambomo")
  if (grepl("^Bal",      sh)) return("Bale")     # matches "Bale"/"Bale"(accented)
  sub("-.*$", "", sh)
}
site_default_loc <- c(Bale = "2019-026")

raw <- do.call(rbind, lapply(excel_sheets(SRC), function(sh) {
  x <- suppressMessages(readxl::read_excel(SRC, sheet = sh, col_types = "text"))
  names(x) <- make.names(names(x))
  creek <- sheet_creek(sh)
  loc <- ifelse(grepl("\\(", x$Site), sub(".*\\(([^)]*)\\).*", "\\1", x$Site), NA)
  if (creek %in% names(site_default_loc))
    loc[is.na(loc)] <- site_default_loc[[creek]]
  data.frame(
    Vial     = x$Vial..,
    Order    = x$Order.Class,
    Family   = x$Family,
    Count    = x$Individual.Count,
    river    = creek,
    locality = loc,
    BOX      = if ("physical.location" %in% names(x)) x$physical.location else NA_character_,
    stringsAsFactors = FALSE)
}))

# Shared-locality vials: a vial number appearing under >1 creek is an ambiguous /
# shared sample (in the prior data this was the "Iboundji + Mengono [shared]"
# vial). Re-encode river/locality so STEP 2's shared-locality detection excludes
# it from per-site metrics, exactly as before. Vials reused across the two Apassa
# hauls (same creek, codes 2019-018 vs 2019-021) are NOT shared and are kept.
.vcreek <- tapply(raw$river, raw$Vial, function(r) length(unique(r)))
for (v in names(.vcreek)[.vcreek > 1]) {
  idx <- which(raw$Vial == v)
  raw$river[idx]    <- paste(sort(unique(raw$river[idx])),    collapse = " + ")
  raw$locality[idx] <- paste(sort(unique(raw$locality[idx])), collapse = " & ")
}

n_start <- nrow(raw)
for (col in c("Vial","Order","Family","river","locality","BOX")) raw[[col]] <- tr(raw[[col]])
raw$Count_raw <- tr(raw$Count)
raw$Count <- suppressWarnings(as.numeric(raw$Count_raw))

drop_nonnum <- raw[is.na(raw$Count) & raw$Count_raw != "", ]
drop_blank  <- raw[raw$Count_raw == "", ]
drop_zero   <- raw[!is.na(raw$Count) & raw$Count <= 0, ]

cat("=====================================================================\n")
cat("STEP 1  Load / clean\n")
cat("=====================================================================\n")
cat(sprintf("Rows read (excl. header): %d\n", n_start))
cat(sprintf("Dropped -- non-numeric Count (%d): %s\n", nrow(drop_nonnum),
            paste(sprintf("vial %s='%s'", drop_nonnum$Vial, drop_nonnum$Count_raw), collapse=", ")))
cat(sprintf("Dropped -- blank Count (%d)\n", nrow(drop_blank)))
cat(sprintf("Dropped -- zero/negative Count (%d)\n", nrow(drop_zero)))

d <- raw[!is.na(raw$Count) & raw$Count > 0, ]
cat(sprintf("Rows retained: %d  (total individuals = %d)\n", nrow(d), sum(d$Count)))

## exact-duplicate vial rows (same Vial/Order/Family/Count/site) -- flag, keep
dupkey <- with(d, paste(Vial,Order,Family,Count,river,locality,sep="|"))
dups <- d[duplicated(dupkey) | duplicated(dupkey, fromLast=TRUE), ]
if (nrow(dups)) {
  cat(sprintf("\n[FLAG] %d rows are exact duplicates (same vial+taxon+count+site) -- KEPT (not silently removed):\n", nrow(dups)))
  print(dups[order(dupkey[duplicated(dupkey)|duplicated(dupkey,fromLast=TRUE)]),
             c("Vial","Order","Family","Count","river","locality","BOX")], row.names=FALSE)
}

# =====================================================================
# STEP 2 -- Flag shared-locality vials
# =====================================================================
d$shared_locality <- grepl("\\+", d$river) | grepl("&", d$locality)
cat("\n=====================================================================\n")
cat("STEP 2  Shared-locality vials (cannot be assigned to one site)\n")
cat("=====================================================================\n")
print(d[d$shared_locality, c("Vial","Order","Family","Count","river","locality")], row.names=FALSE)
cat(sprintf("(%d shared-locality rows, %d individuals -- EXCLUDED from per-site metrics)\n",
            sum(d$shared_locality), sum(d$Count[d$shared_locality])))

## ---- derive Site & Region ------------------------------------------
river_to_site <- function(r) r  # rivers already map 1:1 to sites (Apassa 018+021 both 'Apassa')
d$Site <- ifelse(d$shared_locality, paste0(d$river," [shared]"), d$river)
region_of <- c(Iboundji="North", Mengono="North", Bambomo="South", Apassa="South", Bale="Bale")
d$Region <- region_of[d$Site]

# =====================================================================
# STEP 3+ -- Apply rule block: order fixes, reassignments, family fixes
# =====================================================================
d$Order_orig  <- d$Order
d$Family_orig <- d$Family
d$corr_notes  <- ""
addnote <- function(idx, msg){ d$corr_notes[idx] <<- ifelse(d$corr_notes[idx]=="", msg, paste(d$corr_notes[idx], msg, sep="; ")) }

## (B) Order cell actually a family/other -> reassign
for (bad in names(order_is_really)) {
  idx <- which(d$Order == bad)
  if (length(idx)) {
    rr <- order_is_really[[bad]]
    d$Order[idx] <- rr["order"]
    if (!is.na(rr["family"])) d$Family[idx] <- rr["family"]
    addnote(idx, sprintf("order-cell '%s' reassigned->%s", bad, rr["order"]))
  }
}
## (A) Order spelling
for (bad in names(order_spelling)) {
  idx <- which(d$Order == bad)
  if (length(idx)) { d$Order[idx] <- order_spelling[bad]; addnote(idx, sprintf("order spelling '%s'->'%s'", bad, order_spelling[bad])) }
}
## (D) Gattolliat (before spelling so both spellings caught), then (C) spelling
for (bad in names(gattolliat)) {
  idx <- which(d$Family == bad)
  if (length(idx)) { d$Family[idx] <- gattolliat[bad]; addnote(idx, sprintf("Gattolliat '%s'->Tricorythidae", bad)) }
}
for (bad in names(family_spelling)) {
  idx <- which(d$Family == bad)
  if (length(idx)) { d$Family[idx] <- family_spelling[bad]; addnote(idx, sprintf("family spelling '%s'->'%s'", bad, family_spelling[bad])) }
}

# =====================================================================
# STEP 4 -- Classify every distinct Family label
# =====================================================================
classify_family <- function(f) {
  if (f %in% non_informative_family) return("NON_INFORMATIVE")
  if (f %in% order_level_family)     return("ORDER/CLASS/SUBORDER-LEVEL")
  if (grepl("(idae|inae)$", f))      return("TRUE_FAMILY")
  return("NON_INFORMATIVE")          # catch-all
}
d$FamClass <- vapply(d$Family, classify_family, character(1))

cat("\n=====================================================================\n")
cat("STEP 4  Classification of every distinct Family label (post-fix)\n")
cat("=====================================================================\n")
famtab <- aggregate(Count ~ Family + FamClass, d, sum)
famtab <- famtab[order(famtab$FamClass, -famtab$Count), ]
print(famtab, row.names = FALSE)

# =====================================================================
# STEP 3 -- Inventory of every distinct (Order, Family) pair
# =====================================================================
cat("\n=====================================================================\n")
cat("STEP 3  Inventory: distinct (Order, Family) pairs, counts, sites\n")
cat("=====================================================================\n")
inv <- aggregate(cbind(Count=Count, nrec=1) ~ Order + Family + FamClass, d, sum)
sites_for <- sapply(seq_len(nrow(inv)), function(i){
  paste(sort(unique(d$Site[d$Order==inv$Order[i] & d$Family==inv$Family[i]])), collapse=", ")})
inv$sites <- sites_for
inv <- inv[order(inv$Order, -inv$Count), ]
print(inv[, c("Order","Family","FamClass","nrec","Count","sites")], row.names = FALSE)

# =====================================================================
# STEP 5 -- Per-order cross-site resolution diagnostic
# =====================================================================
# For a group (cleaned Order) at a site: "family-level" if it has >=1
# TRUE_FAMILY record there; "order-only" if the group is present but has
# NO TRUE_FAMILY record. Inconsistent => roll whole group down to order.
real_sites <- c("Iboundji","Mengono","Bambomo","Apassa","Bale")
d$core <- !(d$Order %in% non_informative_group) & !d$shared_locality
grp_orders <- sort(unique(d$Order[d$core]))

diag_rows <- lapply(grp_orders, function(o){
  sub <- d[d$Order==o & !d$shared_locality, ]
  by_site <- split(sub, sub$Site)
  fam_sites <- names(Filter(function(s) any(s$FamClass=="TRUE_FAMILY"), by_site))
  ord_sites <- names(Filter(function(s) !any(s$FamClass=="TRUE_FAMILY"), by_site))
  inconsistent <- length(fam_sites) > 0 && length(ord_sites) > 0
  never_family <- length(fam_sites) == 0
  fams <- sort(unique(sub$Family[sub$FamClass=="TRUE_FAMILY"]))
  data.frame(Order=o,
             sites_at_family = paste(fam_sites, collapse=", "),
             sites_order_only = paste(ord_sites, collapse=", "),
             inconsistent = inconsistent,
             never_at_family = never_family,
             families = paste(fams, collapse=", "))
})
diag <- do.call(rbind, diag_rows)

cat("\n=====================================================================\n")
cat("STEP 5  Cross-site resolution diagnostic (KEY: which groups roll up)\n")
cat("=====================================================================\n")
print(diag[, c("Order","sites_at_family","sites_order_only","inconsistent","never_at_family")], row.names=FALSE)
cat("\nFamilies involved per order:\n")
for (i in seq_len(nrow(diag))) if (nzchar(diag$families[i])) cat(sprintf("  %-14s %s\n", diag$Order[i], diag$families[i]))

# =====================================================================
# STEP 6 -- Determine group target resolution & assign NormTaxon
# =====================================================================
# target = ORDER if inconsistent OR never resolved to family anywhere;
# target = FAMILY if every site with the group reached family level.
target <- setNames(ifelse(diag$inconsistent | diag$never_at_family, "order", "family"), diag$Order)
for (o in names(group_target_override)) target[o] <- group_target_override[o]

d$Group <- d$Order
d$NormTaxon <- NA_character_
d$ResolutionLevel <- NA_character_
d$excluded <- FALSE

class_level <- c(Annelida="class", Mollusca="class", Amphipoda="order",
                 Decapoda="order", Megaloptera="order")

for (i in seq_len(nrow(d))) {
  o <- d$Order[i]
  if (o %in% non_informative_group) {                         # whole non-informative group
    d$NormTaxon[i] <- "Unidentified"; d$ResolutionLevel[i] <- "none"; d$excluded[i] <- TRUE; next
  }
  tg <- unname(target[o])                                     # unname: avoid named-vector identical() pitfall
  if (is.na(tg)) tg <- "family"
  if (tg == "order") {
    d$NormTaxon[i] <- o
    d$ResolutionLevel[i] <- ifelse(o %in% names(class_level), unname(class_level[o]), "order")
    if (d$FamClass[i]=="TRUE_FAMILY") addnote(i, sprintf("rolled up %s->%s", d$Family[i], o))
  } else { # target family
    if (d$FamClass[i]=="TRUE_FAMILY") {
      d$NormTaxon[i] <- d$Family[i]; d$ResolutionLevel[i] <- "family"
    } else {                                                  # unresolved within a family group
      d$NormTaxon[i] <- "Unidentified"; d$ResolutionLevel[i] <- "order"; d$excluded[i] <- TRUE
      addnote(i, sprintf("unresolved within family-level group %s", o))
    }
  }
}
d$Corrected <- nzchar(d$corr_notes)

cat("\n=====================================================================\n")
cat("STEP 6  Group target resolution\n")
cat("=====================================================================\n")
tgt_tab <- data.frame(Order=names(target), Target=unname(target),
                      row.names=NULL)
tgt_tab <- tgt_tab[order(tgt_tab$Target, tgt_tab$Order),]
print(tgt_tab, row.names=FALSE)

# =====================================================================
# Write normalized long table
# =====================================================================
outdf <- data.frame(
  Site            = d$Site,
  LocalityCode    = d$locality,
  Vial            = d$Vial,
  Order           = d$Order,
  OriginalFamily  = d$Family_orig,
  NormTaxon       = d$NormTaxon,
  Count           = d$Count,
  ResolutionLevel = d$ResolutionLevel,
  Corrected       = d$Corrected,
  CorrectionNotes = d$corr_notes,
  SharedLocality  = d$shared_locality,
  Excluded        = d$excluded
)
write.csv(outdf, OUT, row.names = FALSE)
cat(sprintf("\n[written] %s  (%d rows)\n", OUT, nrow(outdf)))

# =====================================================================
# STEP 7 -- Unresolved / non-informative handling & per-site proportion
# =====================================================================
cat("\n=====================================================================\n")
cat("STEP 7  Per-site UNRESOLVED (excluded) abundance\n")
cat("=====================================================================\n")
psite <- aggregate(Count ~ Site, d[!d$shared_locality,], sum)
pun   <- aggregate(Count ~ Site, d[!d$shared_locality & d$excluded,], sum)
names(pun)[2] <- "Unresolved"
m <- merge(psite, pun, all.x=TRUE); m$Unresolved[is.na(m$Unresolved)] <- 0
m$Total <- m$Count; m$pct_unresolved <- round(100*m$Unresolved/m$Total,1)
print(m[order(-m$pct_unresolved), c("Site","Total","Unresolved","pct_unresolved")], row.names=FALSE)

# =====================================================================
# Per-site NormTaxon x Site proportion table (resolved taxa)
# =====================================================================
cat("\n=====================================================================\n")
cat("Per-site NormTaxon proportions (resolved taxa; shared-locality & Unidentified excluded)\n")
cat("=====================================================================\n")
res <- d[!d$shared_locality & !d$excluded, ]
tax_site <- tapply(res$Count, list(res$NormTaxon, res$Site), sum)
tax_site[is.na(tax_site)] <- 0
tax_site <- tax_site[, intersect(real_sites, colnames(tax_site))]
prop <- sweep(tax_site, 2, colSums(tax_site), "/")
print(round(prop, 3))

# sanity: Chironomidae by site
cat("\n[verify] Chironomidae by site:\n")
print(tax_site["Chironomidae", ])

# =====================================================================
# Similarity metrics on NormTaxon (core 2x2 + Bale separate)
# =====================================================================
metric_block <- function(mat, label){
  cat(sprintf("\n----- %s -----\n", label))
  bray <- as.matrix(vegdist(mat, method="bray"))
  jac  <- as.matrix(vegdist(mat, method="jaccard", binary=TRUE))
  hell <- as.matrix(dist(decostand(mat, "hellinger")))
  show_pairs <- function(D, nm){
    cat(sprintf("  %s\n", nm)); print(round(D,3))
  }
  core <- intersect(c("Iboundji","Mengono","Bambomo","Apassa"), rownames(mat))
  pairs_within  <- list(c("Mengono","Iboundji"), c("Bambomo","Apassa"))
  pairs_between <- list(c("Iboundji","Bambomo"), c("Iboundji","Apassa"),
                        c("Mengono","Bambomo"), c("Mengono","Apassa"))
  getp <- function(D,p) if (all(p %in% rownames(D))) D[p[1],p[2]] else NA
  for (nm in c("Bray-Curtis","Jaccard(P/A)","Hellinger")) {}
  D <- list("Bray-Curtis"=bray, "Jaccard(P/A)"=jac, "Hellinger"=hell)
  for (nm in names(D)) {
    w <- sapply(pairs_within,  function(p) getp(D[[nm]],p))
    b <- sapply(pairs_between, function(p) getp(D[[nm]],p))
    cat(sprintf("  %-13s  North(Men-Ibo)=%.3f  South(Bam-Apa)=%.3f | within mean=%.3f  between mean=%.3f\n",
                nm, w[1], w[2], mean(w,na.rm=TRUE), mean(b,na.rm=TRUE)))
  }
  invisible(list(bray=bray,jac=jac,hell=hell))
}

cat("\n=====================================================================\n")
cat("SIMILARITY: within- vs between-region (2x2: North=Ibo/Men, South=Bam/Apa)\n")
cat("=====================================================================\n")
mat_full <- t(tax_site)  # sites x taxa
res_full <- metric_block(mat_full[intersect(c("Iboundji","Mengono","Bambomo","Apassa"),rownames(mat_full)),],
                         "FULL group-specific normalization (NormTaxon)")

## --- Verification: replicate 'mayfly-only rollup' scenario -----------
## (roll ONLY Ephemeroptera to order; keep every other group at family;
##  keep mites/unknown excluded the same way) to compare against anchors.
d2 <- d[!d$shared_locality & !(d$Order %in% non_informative_group), ]
mo_taxon <- ifelse(d2$Order=="Ephemeroptera", "Ephemeroptera",
             ifelse(d2$FamClass=="TRUE_FAMILY", d2$Family, NA))
d2m <- d2[!is.na(mo_taxon), ]; mo_taxon <- mo_taxon[!is.na(mo_taxon)]
ts2 <- tapply(d2m$Count, list(mo_taxon, d2m$Site), sum); ts2[is.na(ts2)] <- 0
ts2 <- ts2[, intersect(real_sites, colnames(ts2))]
metric_block(t(ts2)[intersect(c("Iboundji","Mengono","Bambomo","Apassa"),colnames(ts2)),],
             "VERIFICATION: mayfly-only rollup (anchor check)")

## --- Bale distances to the 4 core sites (reported separately) --------
cat("\n----- Bale vs core sites (Bray-Curtis, reported separately) -----\n")
allmat <- t(tax_site)[intersect(real_sites, colnames(tax_site)),]
brayA <- as.matrix(vegdist(allmat, method="bray"))
if ("Bale" %in% rownames(brayA)) print(round(brayA["Bale",],3))

# mayfly rollup tally (anchor: ~28 rows / ~504 individuals)
may <- d[d$Order=="Ephemeroptera" & !d$shared_locality, ]
cat(sprintf("\n[verify] Ephemeroptera rollup: %d rows, %d individuals -> NormTaxon 'Ephemeroptera'\n",
            nrow(may), sum(may$Count)))

# rule-hit counts by site
cat("\n=====================================================================\n")
cat("Records touched by a correction rule, per site\n")
cat("=====================================================================\n")
print(table(Site=d$Site, Corrected=d$Corrected))
cat("\nRule-hit detail (non-empty CorrectionNotes):\n")
ch <- d[nzchar(d$corr_notes), c("Site","Vial","Order_orig","Family_orig","NormTaxon","Count","corr_notes")]
print(ch, row.names=FALSE)
