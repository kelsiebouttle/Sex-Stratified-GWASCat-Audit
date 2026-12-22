infile <- c("gwas-catalog-download-studies-v1.0.3.1.tsv", "gwas-catalog-download-studies-v1_0_3_1.tsv")
infile <- infile[file.exists(infile)][1]
if (is.na(infile)) stop("Put the GWAS Catalog studies file (v1.0.3.1) in ", getwd())
outfile     <- "gwas_sumstats_by_sex_and_year.csv"
years       <- 2016:2026   # publication years in the table
total_years <- 2016:2025   # years summed in the total row and the summary

# ---- 1. Read the studies: one row per study (GCST accession) -----------------
studies <- read.delim(infile, quote = "", comment.char = "", colClasses = "character",
                      check.names = FALSE, encoding = "UTF-8")
needed <- c("PUBMED ID", "DATE", "DISEASE/TRAIT", "MAPPED_TRAIT", "INITIAL SAMPLE SIZE",
            "FULL SUMMARY STATISTICS")
stopifnot(all(needed %in% names(studies)))
for (col in needed) studies[[col]][is.na(studies[[col]])] <- ""

# ---- 2. Sex named in each study's sample description --------------------------
#   female / male          the description names only that sex
#   both_sexes_mentioned   it names both (e.g. "56,910 men, 86,570 women")
#   unspecified            it names neither (e.g. "10,000 European ancestry individuals")
female_words <- "\\b(females?|women|woman|girls?|mothers?|pregnant|pregnancy|pregnancies|postmenopausal|premenopausal)\\b"
male_words   <- "\\b(males?|men|boys?|fathers?)\\b"
sample_text  <- studies[["INITIAL SAMPLE SIZE"]]
names_female <- grepl(female_words, sample_text, ignore.case = TRUE, perl = TRUE)
names_male   <- grepl(male_words,   sample_text, ignore.case = TRUE, perl = TRUE)
study_sex <- ifelse(names_female & !names_male, "female",
             ifelse(names_male & !names_female, "male",
             ifelse(names_female & names_male, "both_sexes_mentioned", "unspecified")))

# ---- 3. Traits that occur in only one sex ------------------------------------
# Matched, in lower case, against the reported trait and the mapped (EFO) trait.
# - For interaction studies ("trait x exposure interaction") only the trait itself is
#   matched, so an exposure such as "smoking during pregnancy" does not count.
# - Not counted: protein levels named after a sex organ (e.g. "Pregnancy zone protein"),
#   offspring or fetal genotype effects, and illnesses of a parent.
# - A study matching both lists (e.g. "breast or prostate cancer") is not counted.
# - Pregnancy outcomes such as preterm birth only count when the trait says it is the
#   mother's genome ("maternal effect"), because they are also studied in offspring.
female_limited <- c(
  "\\bovar", "endometri", "\\buter(us|ine)\\b", "leiomyoma", "fibroid",
  "cervical (cancer|carcinoma|neoplasia|intraepithelial|length)", "\\bcervix\\b",
  "\\bvulv", "\\bvagin", "menarche", "menopaus", "menstru", "dysmenorrh", "premenstrual",
  "polycystic ovary", "\\bpcos\\b", "\\bpregnan(cy|cies|t)\\b", "gestational (diabetes|hypertension)",
  "pre-?eclampsia", "\\beclampsia", "hyperemesis", "miscarriage",
  "maternal (effect|genetic effect|genotype)",
  "breast (cancer|carcinoma|tumou?r|neoplasm|density|size)", "mammograph",
  "\\bfemale (infertility|genital|pelvic|reproductive|pattern)", "infertility, female",
  "oocyte", "ovulat", "lactation", "hysterectomy", "oophorectomy", "contracepti",
  "hormone replacement", "loss of (chromosome )?x\\b", "hirsutism", "pelvic organ prolapse")
male_limited <- c(
  "prostat", "\\btesticul", "\\btest(is|es)\\b", "\\bsperm\\b", "spermatogen", "spermatozo",
  "azoosperm", "oligosperm", "\\bsemen\\b", "erectile", "hypospadias", "cryptorchid",
  "\\bmale (infertility|fertility|genital|reproductive|breast)", "infertility, male",
  "\\bmale[- ]pattern", "baldness", "balding", "\\bbeard", "voice (breaking|drop)",
  "gyn(a)?ecomastia", "\\bpenile|\\bpenis\\b|\\bscrot", "vasectomy",
  "loss of (chromosome )?y\\b", "\\bchromosome y\\b", "\\by chromosome\\b")
not_limited_words <- c(
  "protein", "associated antigen", "antigen \\d", "phosphatase", "cancer/testis",       # protein levels
  "testis[- ](specific|expressed|enriched)", "analyte", "somascan", "olink",
  "fetal (genotype|genetic)? ?effect", "foetal (genotype|genetic)? ?effect",
  "offspring (genotype|genetic)? ?effect", "child (genotype|genetic)? ?effect",
  "illness(es)? of (mother|father|siblings?)", "biological (mother|father)", "family history",
  "\\bof (mother|father)\\b")
reported <- tolower(studies[["DISEASE/TRAIT"]])
is_interaction <- grepl("\\s+x\\s+|interaction", reported, perl = TRUE)
core_trait <- sub("\\s+x\\s+.*$", "", reported, perl = TRUE)                   # drop " x exposure ..."
core_trait <- gsub("\\([^()]*interaction[^()]*\\)", " ", core_trait, perl = TRUE)  # drop "(... interaction)"
core_trait <- gsub("\\b(pre|post|peri)-?menopausal (women|females)\\b", " ", core_trait, perl = TRUE)
trait_text <- ifelse(is_interaction, core_trait,
                     paste(core_trait, tolower(studies[["MAPPED_TRAIT"]]), sep = " | "))
excluded   <- grepl(paste(not_limited_words, collapse = "|"), reported, perl = TRUE)
hit_female <- grepl(paste(female_limited, collapse = "|"), trait_text, perl = TRUE) & !excluded
hit_male   <- grepl(paste(male_limited,   collapse = "|"), trait_text, perl = TRUE) & !excluded
hit_female <- hit_female & !grepl("\\bmale breast", trait_text, perl = TRUE)  # male breast cancer
sex_limited <- ifelse(hit_female & !hit_male, "female-limited",
               ifelse(hit_male & !hit_female, "male-limited", ""))

# ---- 4. Studies with full summary statistics in the Catalog ------------------
has_sumstats   <- studies[["FULL SUMMARY STATISTICS"]] == "yes"
both_sex_trait <- has_sumstats & sex_limited == ""                     # trait found in both sexes
one_sex_ss     <- both_sex_trait & study_sex %in% c("female", "male")  # female- or male-specific
not_specific   <- both_sex_trait & study_sex %in% c("unspecified", "both_sexes_mentioned")

# ---- 5. Female and male analyses of the same trait ----------------------------
# "The same trait" = the same reported trait once sex words are removed, so that
# e.g. "Testosterone levels (male)" and "Testosterone levels (female)" match.
sex_words <- "(males?|females?|men|women|boys|girls|man|woman)"
norm_trait <- function(x) {
  x <- tolower(x)
  x <- gsub(paste0("\\([^()]*\\b", sex_words, "\\b[^()]*\\)"), " ", x, perl = TRUE)
  x <- gsub(paste0("\\b(in|among|for)\\s+(the\\s+)?", sex_words, "\\b"), " ", x, perl = TRUE)
  x <- gsub("\\b(male|female|sex)[- ]specific\\b", " ", x, perl = TRUE)
  x <- gsub(paste0("\\b", sex_words, "\\b"), " ", x, perl = TRUE)
  trimws(gsub("[^a-z0-9]+", " ", x))
}
pmid      <- studies[["PUBMED ID"]]
trait_key <- norm_trait(studies[["DISEASE/TRAIT"]])
paired_pmids <- function(use) {   # publications with a female and a male study of the same trait
  ok   <- use & trait_key != ""
  both <- tapply(study_sex[ok], paste(pmid[ok], trait_key[ok], sep = "\t"),
                 function(s) length(unique(s)) == 2)
  unique(sub("\t.*$", "", names(both)[both]))
}
matched_pmids  <- paired_pmids(one_sex_ss)                                              # both with summary statistics
analysed_pmids <- paired_pmids(sex_limited == "" & study_sex %in% c("female", "male"))  # with or without

# ---- 6. One row per publication (PubMed ID) and its group ----------------------
pub_year   <- as.integer(substr(studies[["DATE"]], 1, 4))
first_year <- tapply(pub_year, pmid, function(v) v[1])
any_of     <- function(x) as.vector(tapply(x, pmid, any))
papers <- data.frame(
  pmid         = names(first_year),
  year         = as.vector(first_year),
  any_sumstats = any_of(has_sumstats),
  female       = any_of(one_sex_ss & study_sex == "female"),
  male         = any_of(one_sex_ss & study_sex == "male"),
  not_specific = any_of(not_specific),
  sex_limited  = any_of(has_sumstats & sex_limited != ""),
  stringsAsFactors = FALSE)
papers$matched  <- papers$pmid %in% matched_pmids
papers$analysed <- papers$pmid %in% analysed_pmids

groups <- c("Female + male, same trait",        # paired female- and male-specific summary statistics
            "Female + male, different traits",
            "Female only",
            "Male only",
            "Preliminary combined sex",         # sex not stated, or both sexes listed
            "Sex-limited traits only",
            "No summary statistics")
papers$group <- with(papers,
  ifelse(matched,          groups[1],
  ifelse(female & male,    groups[2],
  ifelse(female,           groups[3],
  ifelse(male,             groups[4],
  ifelse(not_specific,     groups[5],
  ifelse(sex_limited,      groups[6],
                           groups[7])))))))
papers$group <- factor(papers$group, levels = groups)

# ---- 7. Count publications per year, add a total row ---------------------------
shown <- papers[papers$year %in% years, ]
yf    <- factor(shown$year, levels = years)
counts <- data.frame(year = as.character(years),
                     papers = as.vector(table(yf)),
                     with_sumstats = as.vector(tapply(shown$any_sumstats, yf, sum)),
                     female_male_analyses = as.vector(tapply(shown$analysed, yf, sum)),
                     unclass(table(yf, shown$group))[, groups, drop = FALSE],
                     check.names = FALSE, row.names = NULL)
counts[is.na(counts)] <- 0
names(counts)[4] <- "Female + male analyses of the same trait (any summary statistics)"
in_total <- counts$year %in% as.character(total_years)
total <- data.frame(year = paste0(min(total_years), "-", max(total_years)),
                    t(colSums(counts[in_total, -1])), check.names = FALSE)
counts <- rbind(counts, total)
write.csv(counts, outfile, row.names = FALSE)
