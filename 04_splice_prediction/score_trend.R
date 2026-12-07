# Usage: Rscript score_trend.R candidate_table.tsv.gz trend.tsv [agreement_by_bin.tsv]
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(2, 3))
source_path <- args[1]
candidates <- read.delim(source_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(!anyDuplicated(candidates[c("event", "variant", "tissue")]))
candidates <- subset(candidates, step1_het_direction_state == "ONE_DIRECTION")

# The slope describes a one-category step in the five plotted, ordered bins.
fit_slope <- function(counts) {
  fit <- glm(cbind(agreements, opposites) ~ band, data = counts, family = binomial(),
             control = glm.control(epsilon = 1e-12))
  stopifnot(fit$converged, !fit$boundary, all(is.finite(coef(fit))))
  unname(coef(fit)["band"])
}

test_model <- function(model, state, score) {
  matched <- startsWith(state, "MATCH")
  evaluable <- matched | state == "OPPOSITE"
  selected <- candidates[evaluable, c("event", "variant", "tissue")]
  selected$agrees <- as.integer(matched[evaluable])
  selected$chromosome <- as.integer(sub(":.*", "", selected$variant))
  selected$band <- findInterval(score[evaluable], c(0.01, 0.05, 0.10, 0.20))
  stopifnot(!anyNA(selected), all(score[evaluable] > 0))
  grouped <- aggregate(
    cbind(agreements = selected$agrees, opposites = 1L - selected$agrees),
    by = selected[c("chromosome", "band")], FUN = sum
  )
  chromosomes <- sort(unique(grouped$chromosome))
  stopifnot(all(chromosomes %in% 1:18), length(chromosomes) > 1)
  beta <- fit_slope(grouped)
  omit_one <- vapply(chromosomes, function(chr) {
    fit_slope(grouped[grouped$chromosome != chr, ])
  }, numeric(1))

  # Final Fig. 2C centers the leave-one-chromosome slopes on their mean.
  # All rows from a chromosome are omitted together, across events and tissues.
  g <- length(chromosomes)
  se <- sqrt((g - 1) / g * sum((omit_one - mean(omit_one))^2))
  critical <- qt(0.975, df = g - 1)
  trend <- data.frame(
    model = model, n_event_snv_tissue = nrow(selected), n_events = length(unique(selected$event)),
    n_autosomes = g, n_agree = sum(selected$agrees), log_OR = beta, jackknife_SE = se,
    OR_per_bin = exp(beta), CI95_low = exp(beta - critical * se),
    CI95_high = exp(beta + critical * se), p_two_sided = 2 * pt(-abs(beta / se), df = g - 1),
    min_OR_omit_one_chromosome = exp(min(omit_one)), max_OR_omit_one_chromosome = exp(max(omit_one))
  )
  bins <- do.call(rbind, lapply(0:4, function(i) {
    band <- selected[selected$band == i, ]
    data.frame(model=model, bin=i, n=nrow(band), agree=sum(band$agrees),
               events=length(unique(band$event)))
  }))
  list(trend=trend, bins=bins)
}

models <- list(
  test_model("SpliceAI", candidates$SA_state, candidates$SA_max_abs_directional_delta),
  test_model("Pangolin", candidates$default_PG_state, candidates$default_PG_score)
)
results <- do.call(rbind, lapply(models, "[[", "trend"))
results$p_Holm <- p.adjust(results$p_two_sided, method = "holm")
write.table(results, args[2], sep="\t", row.names=FALSE, quote=FALSE)
if (length(args) == 3) {
  bins <- do.call(rbind, lapply(models, "[[", "bins"))
  write.table(bins, args[3], sep="\t", row.names=FALSE, quote=FALSE)
}
