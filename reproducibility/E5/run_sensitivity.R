# Usage: Rscript run_sensitivity.R <analysis-project> <output-directory>
# Reads the submitted UK analysis inputs and writes comparison tables only.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
project <- normalizePath(args[[1]], mustWork = TRUE)
output <- normalizePath(args[[2]], mustWork = TRUE)
input <- function(...) file.path(project, ...)

target <- "share_bangladeshi"
analysis <- readRDS(input("data", "processed", "oa_ethnic_density_network_analysis.rds"))
submitted <- readRDS(input("outputs", "models", "mgm_uk_share_bangladeshi.rds"))
vars <- submitted$var_names
nation <- substr(analysis$oa21cd, 1L, 1L)
stopifnot(!anyNA(nation), all(nation %in% c("E", "W", "S", "N")),
          !anyDuplicated(analysis$oa21cd), vars[[1]] == target)
in_gb <- nation %in% c("E", "W", "S")
gb <- analysis[in_gb, ]
uk_complete <- complete.cases(analysis[vars])
stopifnot(sum(uk_complete) == submitted$n_complete,
          all(analysis[[target]][!in_gb] == 0))
cat("Complete cases by nation in the submitted fit:\n")
print(table(nation[uk_complete]))

# Reuse the submitted preparation function without sourcing scripts that write outputs.
prep_env <- new.env()
sys.source(input("R", "utils.R"), envir = prep_env)
prep_env$CONFIG <- list(model = list(min_complete_cases = 500, transform_proportions = TRUE))
expressions <- parse(input("R", "05_network_models.R"))
is_prep <- function(expr) {
  is.call(expr) && identical(expr[[1L]], quote(`<-`)) &&
    identical(expr[[2L]], quote(prepare_mgm_data))
}
definitions <- Filter(is_prep, as.list(expressions))
stopifnot(length(definitions) == 1L)
eval(definitions[[1L]], envir = prep_env)
gb_prepared <- prep_env$prepare_mgm_data(gb, vars)
stopifnot(identical(gb_prepared$var_names, vars),
          identical(gb_prepared$type, submitted$type),
          identical(gb_prepared$level, submitted$level), all(submitted$type == "g"),
          gb_prepared$n == sum(uk_complete & in_gb))

# Reproduce the submitted correlation row on original shares, including the other ethnic groups.
saved_cor <- read.csv(input("outputs", "tables", "numeric_correlation_matrix_long.csv"))
saved_cor <- subset(saved_cor, var1 == target & var2 != target)
stopifnot(!anyDuplicated(saved_cor$var2), all(setdiff(vars, target) %in% saved_cor$var2))
cor_row <- function(data) {
  vapply(saved_cor$var2, function(v) {
    stats::cor(data[[target]], data[[v]], method = "pearson", use = "pairwise.complete.obs")
  }, numeric(1), USE.NAMES = FALSE)
}
pair_n <- function(data) {
  vapply(saved_cor$var2, function(v) sum(complete.cases(data[c(target, v)])), integer(1))
}
uk_r <- cor_row(analysis)
gb_r <- cor_row(gb)
stopifnot(isTRUE(all.equal(uk_r, saved_cor$correlation, tolerance = 1e-12)))
cor_comparison <- data.frame(variable = saved_cor$var2,
                             uk_n = pair_n(analysis), gb_n = pair_n(gb),
                             uk_r = uk_r, gb_r = gb_r, gb_minus_uk_r = gb_r - uk_r)
cor_comparison <- cor_comparison[order(-abs(cor_comparison$uk_r)), ]

edge_csv <- read.csv(input("outputs", "tables", "edges_uk_share_bangladeshi.csv"))
idx <- cbind(match(edge_csv$node1, vars), match(edge_csv$node2, vars))
stopifnot(!anyNA(idx), isTRUE(all.equal(submitted$model$pairwise$wadj[idx], edge_csv$weight,
                                       tolerance = 1e-12)))

# Use the exact estimation options recorded in the saved fit, including defaults.
settings <- submitted$model$call
stopifnot(all(settings$weights == 1))
setting_names <- c("lambdaSeq", "lambdaSel", "lambdaFolds", "lambdaGam", "alphaSeq",
                   "alphaSel", "alphaFolds", "alphaGam", "k", "moderators", "ruleReg",
                   "threshold", "method", "binarySign", "scale", "overparameterize",
                   "thresholdCat", "signInfo")
stopifnot(all(setting_names %in% names(settings)))
cat("Fitting Great Britain MGM:", gb_prepared$n, "complete cases,", length(vars), "nodes\n")
cat(R.version.string, " / mgm ", as.character(packageVersion("mgm")),
    " / glmnet ", as.character(packageVersion("glmnet")), "\n", sep = "")
gb_fit <- do.call(mgm::mgm, c(list(data = gb_prepared$data, type = gb_prepared$type,
                                 level = gb_prepared$level, pbar = FALSE), settings[setting_names]))

adj_summary <- function(fit) {
  positions <- seq_along(vars)[-1L]
  weight <- fit$pairwise$wadj[1L, positions]
  sign <- fit$pairwise$signs[1L, positions]
  present <- weight > 0
  stopifnot(all(sign[present] %in% c(-1, 1)))
  rank <- rep(NA_integer_, length(weight))
  rank[present] <- as.integer(rank(-weight[present], ties.method = "first"))
  list(magnitude = weight, sign = ifelse(present, sign, NA), rank = rank,
       signed = ifelse(present, sign * weight, 0))
}
uk <- adj_summary(submitted$model)
g <- adj_summary(gb_fit)
edge_comparison <- data.frame(
  variable = vars[-1L], uk_model_n = submitted$n_complete, gb_model_n = gb_prepared$n,
  uk_rank = uk$rank, gb_rank = g$rank, uk_magnitude = uk$magnitude, gb_magnitude = g$magnitude,
  uk_sign = uk$sign, gb_sign = g$sign, uk_signed_weight = uk$signed, gb_signed_weight = g$signed,
  gb_minus_uk_signed_weight = g$signed - uk$signed,
  retained_in_both = !is.na(uk$rank) & !is.na(g$rank)
)
edge_comparison <- edge_comparison[order(edge_comparison$uk_rank, edge_comparison$gb_rank), ]
write.csv(cor_comparison, file.path(output, "pearson_uk_vs_gb.csv"), row.names = FALSE, na = "")
write.csv(edge_comparison, file.path(output, "mgm_uk_vs_gb.csv"), row.names = FALSE, na = "")

cat("Leading correlations by absolute UK correlation:\n")
print(head(cor_comparison, 10), row.names = FALSE)
cat("Leading associations in either fit:\n")
top <- subset(edge_comparison, uk_rank <= 5L | gb_rank <= 5L)
print(top[c("variable", "uk_rank", "gb_rank", "uk_signed_weight", "gb_signed_weight")], row.names = FALSE)
cat("Retained edges UK / GB / both:", sum(!is.na(uk$rank)), sum(!is.na(g$rank)),
    sum(edge_comparison$retained_in_both), "\n")
