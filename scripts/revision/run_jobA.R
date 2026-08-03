# run_jobA.R — ejecuta r01+r02+r03 en secuencia (análisis baratos, sin modelos).
# Uso: Rscript scripts/revision/run_jobA.R  (cwd = raíz del repo)

for (s in c("scripts/revision/r01_sample_accounting.R",
            "scripts/revision/r02_domain_recount.R",
            "scripts/revision/r03_fold_scheme.R")) {
  cat("\n========== ", s, " ==========\n")
  tryCatch(source(s, echo = FALSE),
           error = function(e) cat("ERROR en", s, ":", conditionMessage(e), "\n"))
}
cat("\n== JOB A COMPLETO ==\n")
