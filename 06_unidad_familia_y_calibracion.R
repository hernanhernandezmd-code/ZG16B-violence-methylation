# 06 — The family as the unit of analysis, and permutation calibration of the directional tests
#
# Added after an editor noted that the 116 discovery participants are nested within 42 families. Two questions:
# (1) what remains of the discovery when the independent unit is the family (effective sample size from the
#     within-family resemblance of methylation, a between-family model on the 42 family means, and a null
#     distribution obtained by permuting the violence score between families);
# (2) what the directional tests are worth once the correlation among the eight promoter probes is respected
#     (permutation of exposure in place of the exact binomial test, plus a magnitude test).
# Loading and models are those of 01, 01b, 02 and 03; the primary model is refitted first as a control.
# Paper section: Methods 2.3.2-2.3.4; Results 3.6-3.9; Supplementary Tables S12-S14
# Input:  GSE226085 processed matrix and SOFT file (BU); GSE239521 and GSE239520 IDATs and SOFT files (CM)
# Output: outputs/F1_familia_locus.csv, F2_familia_genoma.csv, F3_calibracion_direccional.csv,
#         F4_correlacion_sondas.csv, F0_locus_<GSE>.RDS (cache of the eight probes), sessionInfo_06.txt
# Run time: about 25 min (the permutation between families is sequential, to keep memory low)

# ---- 1. Packages, paths and locus -------------------------------------------------------------------
suppressMessages({
  library(data.table); library(limma); library(EpiDISH); library(splines)
  library(impute); library(nlme)                           # KNN imputation; random-intercept models
  library(minfi); library(wateRmelon)                      # IDATs and dasen
})
set.seed(42)
BU  <- "data/GSE226085"                              # GSE226085 (edit to the local path)
CM  <- "data/evaluation"                                  # GSE239521 and GSE239520 (edit to the local path)
OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)
N_PERM_FAM <- 2000                                         # permutations between families (discovery)
N_PERM_EVA <- 20000                                        # permutations of exposure (directional tests)
N_AZAR     <- 3000                                         # random probes for the typical ICC

LOCUS <- data.table(
  cpg = c("cg01037823","cg16934444","cg03096107","cg06274007",   # TSS200 -> negative
          "cg19128189","cg08829024","cg12475088","cg04543077"),  # TSS1500 -> positive
  region   = rep(c("TSS200","TSS1500"), each = 4),
  dir_pred = rep(c(-1, 1), each = 4))

# ---- 2. Phenotypes from the GEO SOFT files of the three cohorts -------------------------------------
fenotipos <- list()
for (g in c("GSE226085", "GSE239521", "GSE239520")) {
  fichero <- if (g == "GSE226085") file.path(BU, "GSE226085.txt") else file.path(CM, paste0(g, ".txt"))
  li  <- gsub("\r", "", readLines(fichero))
  idx <- grep("^\\^SAMPLE", li)                            # start of each sample block
  gsm <- sub(".*= ", "", grep("^!Sample_geo_accession", li, value = TRUE))
  blo <- cut(seq_along(li), breaks = c(idx, length(li) + 1), right = FALSE, labels = FALSE)
  ch  <- data.table(b = blo[grep("^!Sample_characteristics_ch1", li)],
                    t = sub("^!Sample_characteristics_ch1 = ", "",
                            grep("^!Sample_characteristics_ch1", li, value = TRUE)))
  ch[, campo := trimws(sub(":.*", "", t))]
  ch[, valor := trimws(sub("^[^:]*:", "", t))]
  ch[, geo   := gsm[b]]
  ph <- as.data.table(dcast(ch, geo ~ campo, value.var = "valor"))
  setnames(ph, make.names(names(ph)))
  sup <- grep("^!Sample_supplementary_file", li, value = TRUE)
  if (length(sup)) {                                       # IDAT base names (evaluation cohorts)
    bs <- data.table(geo = gsm[blo[grep("^!Sample_supplementary_file", li)]], f = sub(".*= ", "", sup))
    bs <- bs[grepl("_Grn", f)]
    bs[, base := sub("_Grn.idat.gz$", "", basename(f))]
    ph <- merge(ph, bs[, .(geo, base)], by = "geo", all.x = TRUE)
  }
  fenotipos[[g]] <- ph[]
}

# ---- 3. Discovery cohort, loaded and imputed as in 01b ----------------------------------------------
ph <- fenotipos[["GSE226085"]]
ph[, `:=`(violencia = suppressWarnings(as.numeric(violence.trauma)), edad = suppressWarnings(as.numeric(age)),
          sexo = gender, familia = extended.family, lote = plate, col = individual)]
ph[, usar := grepl("^Y|^y|TRUE|1", passed.methylation.quality.control) &
             grepl("^Y|^y|TRUE|1", included.in.final.analytical.sample)]
cab <- fread(file.path(BU, "GSE226085_geo_igp_processed_matrix_v1.csv.gz"), nrows = 0)
B <- fread(file.path(BU, "GSE226085_geo_igp_processed_matrix_v1.csv.gz"),
           select = setdiff(names(cab), grep("Detection", names(cab), value = TRUE)),
           showProgress = FALSE)
cg <- B[[1]]
B  <- as.matrix(B[, -1])
rownames(B) <- cg
com <- intersect(colnames(B), ph$col)
ph  <- ph[match(com, col)]
B   <- B[, com, drop = FALSE]
B <- B[rowMeans(is.na(B)) < 0.05 & !grepl("^rs|^ch\\.", rownames(B)), , drop = FALSE]
data(centEpiFibIC.m)
ph[, Epi := epidish(beta.m = B, ref.m = centEpiFibIC.m, method = "RPC")$estF[, "Epi"]]
ok <- ph$usar & !is.na(ph$violencia) & !is.na(ph$edad) & !is.na(ph$Epi)
ok[is.na(ok)] <- FALSE
stopifnot(nrow(B) == 736065, sum(ok) == 116)               # as published

d <- data.frame(y    = ph$violencia[ok],
                edad = ph$edad[ok],
                sexo = droplevels(factor(ph$sexo[ok])),
                Epi  = ph$Epi[ok],
                lote = droplevels(factor(ph$lote[ok])),
                fam  = factor(as.character(ph$familia[ok])))
dis <- model.matrix(~ y + ns(edad, 3) + sexo + lote + ns(Epi, 4), data = d)   # primary design
Bknn <- impute.knn(B[, ok, drop = FALSE], k = 10, maxp = 1500, rng.seed = 42)$data
rm(B); gc()
M <- pmin(pmax(Bknn, 1e-4), 1 - 1e-4); M <- log2(M / (1 - M))
rm(Bknn); gc()

n   <- ncol(M)                                             # participants
p   <- ncol(dis)                                           # model terms
G   <- nlevels(d$fam)                                      # families
m_g <- as.vector(table(d$fam))                             # members per family
cat(sprintf("Descubrimiento: n = %d | %d familias | tamaño mediano %g (rango %d-%d) | familias de un integrante: %d\n",
            n, G, median(m_g), min(m_g), max(m_g), sum(m_g == 1)))

# Control: the primary model of the article
ttM <- topTable(eBayes(lmFit(M, dis)), coef = 2, number = Inf, sort.by = "none")
lambdaM <- median(qchisq(ttM$P.Value, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
cat(sprintf("Control del modelo primario: λ = %.3f | FDR<0.05: %d\n", lambdaM, sum(ttM$adj.P.Val < 0.05)))
stopifnot(sum(ttM$adj.P.Val < 0.05) == 22, abs(lambdaM - 1.033) < 0.001)

# ---- 4. Covariates removed once (Frisch-Waugh), ordinary t statistic --------------------------------
Z  <- dis[, -2, drop = FALSE]                              # covariates, with the intercept
Q  <- qr(Z)
Mr <- t(qr.resid(Q, t(M)))                                 # methylation residuals
rownames(Mr) <- rownames(M)
ss_M <- rowSums(Mr^2)
gl   <- n - p                                              # residual degrees of freedom

yr    <- qr.resid(Q, d$y)                                  # residualized violence score (individual scores)
syy   <- sum(yr^2)
b_obs <- as.vector(Mr %*% yr) / syy
t_obs <- b_obs / sqrt((ss_M - b_obs^2 * syy) / gl / syy)   # ordinary t of every probe
names(t_obs) <- rownames(M)
p_obs <- 2 * pt(-abs(t_obs), gl)
cat(sprintf("Mismo modelo con t ordinaria: λ = %.3f | FDR<0.05: %d\n",
            median(qchisq(p_obs, 1, lower.tail = FALSE)) / qchisq(0.5, 1), sum(p.adjust(p_obs, "BH") < 0.05)))

# ---- 5. A: within-family resemblance and effective sample size --------------------------------------
set.seed(42)
azar <- sample(rownames(M), N_AZAR)                        # random probes
cgs  <- c(LOCUS$cpg, azar)
dd <- data.frame(m = M[cgs[1], ], dis[, -1], fam = d$fam)  # same fixed effects as the primary model
names(dd) <- make.names(names(dd))
f_mixto <- as.formula(paste("m ~", paste(setdiff(names(dd), c("m", "fam")), collapse = " + ")))
icc <- rep(NA_real_, length(cgs))
for (i in seq_along(cgs)) {
  dd$m <- M[cgs[i], ]
  fit <- try(lme(f_mixto, random = ~ 1 | fam, data = dd, method = "REML",
                 control = lmeControl(opt = "optim")), silent = TRUE)
  if (inherits(fit, "try-error")) next                     # the model did not converge: ICC stays missing
  vc <- as.numeric(VarCorr(fit)[, "Variance"])             # family variance, residual variance
  icc[i] <- vc[1] / sum(vc)
}
icc_locus <- icc[seq_len(nrow(LOCUS))]
icc_azar  <- icc[-seq_len(nrow(LOCUS))]
icc_med   <- median(icc_azar, na.rm = TRUE)
n_ef_med  <- sum(m_g / (1 + (m_g - 1) * icc_med))          # effective n at the median ICC
n_ef_locus <- rep(NA_real_, nrow(LOCUS))
for (i in seq_len(nrow(LOCUS))) n_ef_locus[i] <- sum(m_g / (1 + (m_g - 1) * icc_locus[i]))
cat(sprintf("ICC familiar en %d sondas al azar: mediana %.3f (P25 %.3f - P75 %.3f) | n efectivo en la mediana: %.1f\n",
            N_AZAR, icc_med, quantile(icc_azar, .25, na.rm = TRUE), quantile(icc_azar, .75, na.rm = TRUE), n_ef_med))
cat(sprintf("ICC en las 8 sondas de ZG16B: %.3f a %.3f | n efectivo: %.1f a %.1f\n",
            min(icc_locus), max(icc_locus), min(n_ef_locus), max(n_ef_locus)))

# ---- 6. B: between-family model (42 family means) ---------------------------------------------------
Zf <- model.matrix(~ 0 + fam, d)                           # family indicators
Mf <- sweep(Mr %*% Zf, 2, m_g, "/")                        # family means of the methylation residuals
yf <- as.vector(yr %*% Zf) / m_g                           # family means of the residualized score
ttF <- topTable(eBayes(lmFit(Mf, cbind(1, yf), weights = matrix(m_g, nrow(Mf), G, byrow = TRUE))),
                coef = 2, number = Inf, sort.by = "none")
lambdaF <- median(qchisq(ttF$P.Value, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
cat(sprintf("Entre familias (n = %d): λ = %.3f | FDR<0.05: %d | FDR mínimo %.3f\n",
            G, lambdaF, sum(ttF$adj.P.Val < 0.05), min(ttF$adj.P.Val)))

# ---- 7. C: permutation of the violence score between families ---------------------------------------
vf   <- tapply(d$y, d$fam, mean)                           # score of each family
famc <- as.character(d$fam)
idx  <- match(LOCUS$cpg, rownames(M))                      # rows of the locus

# Age interaction of 03 in the discovery cohort, observed (individual scores)
d$edad_c <- d$edad - median(d$edad)
Yl <- t(M[LOCUS$cpg, ])                                    # 116 x 8
Xi <- cbind(model.matrix(~ y + ns(edad, 3) + ns(Epi, 4) + sexo + lote, data = d), yi = d$y * d$edad_c)
fi <- lm.fit(Xi, Yl)
ti_obs <- fi$coefficients["yi", ] /
          sqrt(colSums(fi$residuals^2) / (n - ncol(Xi)) * chol2inv(qr.R(fi$qr))[ncol(Xi), ncol(Xi)])
ki_obs <- sum(sign(ti_obs) == LOCUS$dir_pred)              # probes moving toward the discovery sign
si_obs <- sum(LOCUS$dir_pred * ti_obs)                     # signed sum of t
stopifnot(ki_obs == 7)                                     # as published (03)

maxt <- nfdr <- lamp <- ki <- si <- rep(NA_real_, N_PERM_FAM)
tloc <- matrix(NA_real_, N_PERM_FAM, nrow(LOCUS))
dp <- d
for (i in 0:N_PERM_FAM) {
  if (i == 0) {
    yp <- as.numeric(vf[famc])                             # observed: every member carries the family score
  } else {
    set.seed(1000 + i)
    yp <- as.numeric(setNames(sample(as.vector(vf)), names(vf))[famc])   # unnamed sample, then the names
  }
  yrp <- qr.resid(Q, yp)
  syp <- sum(yrp^2)
  bp  <- as.vector(Mr %*% yrp) / syp
  tp  <- bp / sqrt((ss_M - bp^2 * syp) / gl / syp)         # genome-wide t under this assignment
  pp  <- 2 * pt(-abs(tp), gl)
  if (i == 0) {
    t_obs_f <- tp; p_obs_f <- pp
    next
  }
  dp$y <- yp
  Xp <- cbind(model.matrix(~ y + ns(edad, 3) + ns(Epi, 4) + sexo + lote, data = dp), yi = yp * d$edad_c)
  fp <- lm.fit(Xp, Yl)
  tip <- fp$coefficients["yi", ] /
         sqrt(colSums(fp$residuals^2) / (n - ncol(Xp)) * chol2inv(qr.R(fp$qr))[ncol(Xp), ncol(Xp)])
  maxt[i] <- max(abs(tp))                                  # largest statistic of the array
  nfdr[i] <- sum(p.adjust(pp, "BH") < 0.05)                # probes at FDR < .05
  lamp[i] <- median(qchisq(pp, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
  tloc[i, ] <- tp[idx]
  ki[i] <- sum(sign(tip) == LOCUS$dir_pred)
  si[i] <- sum(LOCUS$dir_pred * tip)
  if (i %% 200 == 0) cat(sprintf("  permutación %d de %d\n", i, N_PERM_FAM))
}
stopifnot(length(unique(round(lamp, 6))) > N_PERM_FAM / 2) # a null that does not vary is not a permutation

nfdr_obs_f <- sum(p.adjust(p_obs_f, "BH") < 0.05)
genoma <- data.table(
  cantidad = c("n", "familias", "ICC mediana (3000 sondas)", "ICC P25", "ICC P75", "n efectivo en la ICC mediana",
               "lambda primario", "FDR<0.05 primario", "lambda entre familias", "FDR<0.05 entre familias",
               "FDR minimo entre familias", "permutaciones", "FDR<0.05 observado con puntaje familiar",
               "nulo: mediana de FDR<0.05", "nulo: proporcion con >=1 FDR<0.05", "nulo: proporcion con >=22 FDR<0.05",
               "p empirico de >=22 FDR<0.05", "nulo: lambda mediana", "nulo: lambda P2.5", "nulo: lambda P97.5",
               "max|t| observado", "nulo: P95 de max|t|", "interaccion edad descubrimiento: k de 8",
               "interaccion edad descubrimiento: p permutacion (conteo)",
               "interaccion edad descubrimiento: p permutacion (suma de t)"),
  valor = c(n, G, icc_med, quantile(icc_azar, .25, na.rm = TRUE), quantile(icc_azar, .75, na.rm = TRUE), n_ef_med,
            lambdaM, sum(ttM$adj.P.Val < 0.05), lambdaF, sum(ttF$adj.P.Val < 0.05), min(ttF$adj.P.Val),
            N_PERM_FAM, nfdr_obs_f, median(nfdr), mean(nfdr >= 1), mean(nfdr >= 22),
            (1 + sum(nfdr >= 22)) / (1 + N_PERM_FAM),      # empirical p of 22 or more probes
            median(lamp), quantile(lamp, .025), quantile(lamp, .975), max(abs(t_obs)), quantile(maxt, .95),
            ki_obs, (1 + sum(ki >= ki_obs)) / (1 + N_PERM_FAM), (1 + sum(si >= si_obs)) / (1 + N_PERM_FAM)))
genoma[, valor := signif(valor, 4)]
cat("\n=== El genoma con la familia como unidad ===\n")
print(genoma)
fwrite(genoma, file.path(OUT, "F2_familia_genoma.csv"))

locus <- merge(LOCUS,
               data.table(cpg = rownames(M), coef = ttM$logFC, p_primario = ttM$P.Value,
                          fdr_primario = ttM$adj.P.Val, rango_primario = rank(ttM$P.Value),
                          coef_familias = ttF$logFC, p_familias = ttF$P.Value,
                          fdr_familias = ttF$adj.P.Val, rango_familias = rank(ttF$P.Value)),
               by = "cpg", sort = FALSE)
locus[, icc := icc_locus]
locus[, n_efectivo := n_ef_locus]
locus[, p_perm := NA_real_]                                # per probe, not corrected for the array
locus[, p_perm_genoma := NA_real_]                         # against the largest statistic of the array
for (j in seq_len(nrow(LOCUS))) {
  set(locus, j, "p_perm", (1 + sum(abs(tloc[, j]) >= abs(t_obs_f[idx[j]]))) / (1 + N_PERM_FAM))
  set(locus, j, "p_perm_genoma", (1 + sum(maxt >= abs(t_obs_f[idx[j]]))) / (1 + N_PERM_FAM))
}
stopifnot(identical(locus$cpg, LOCUS$cpg))
cat("\n=== Locus ZG16B con la familia como unidad ===\n")
print(locus[, .(cpg, region, ICC = round(icc, 3), n_efectivo = round(n_efectivo, 1),
                p_primario = signif(p_primario, 2), p_familias = signif(p_familias, 2),
                fdr_familias = signif(fdr_familias, 2), rango_familias,
                p_perm = signif(p_perm, 2), p_perm_genoma = signif(p_perm_genoma, 2))])
fwrite(locus, file.path(OUT, "F1_familia_locus.csv"))
rm(M, Mr, Mf); gc()

# ---- 8. D: evaluation cohorts, loaded as in 01 and 02 (the eight probes are cached) -----------------
evaluacion <- list()
for (g in c("GSE239521", "GSE239520")) {
  cache <- file.path(OUT, sprintf("F0_locus_%s.RDS", g))
  if (file.exists(cache)) {
    evaluacion[[g]] <- readRDS(cache)
    next
  }
  ph2   <- fenotipos[[g]]
  bases <- file.path(CM, g, ph2$base)
  okf   <- file.exists(paste0(bases, "_Grn.idat.gz")) & file.exists(paste0(bases, "_Red.idat.gz"))
  ph2 <- ph2[okf]; bases <- bases[okf]
  rg <- read.metharray(basenames = bases, force = TRUE)
  colnames(rg) <- ph2$geo
  ms <- preprocessRaw(rg); rm(rg); gc()
  B2 <- getBeta(dasen(ms)); rm(ms); gc()                   # dasen normalization (wateRmelon)
  ph2[, Epi := epidish(beta.m = B2, ref.m = centEpiFibIC.m, method = "RPC")$estF[, "Epi"]]
  ph2[, malt := ifelse(grepl("maltreat", group, ignore.case = TRUE), 1,
               ifelse(grepl("typically", group, ignore.case = TRUE), 0, NA))]   # 1 = maltreatment
  ph2[, edad := suppressWarnings(as.numeric(age))]
  M2 <- B2[LOCUS$cpg, , drop = FALSE]
  M2[] <- log2(pmin(pmax(M2, 1e-4), 1 - 1e-4) / (1 - pmin(pmax(M2, 1e-4), 1 - 1e-4)))
  rm(B2); gc()
  evaluacion[[g]] <- list(ph = ph2, M = M2)
  saveRDS(evaluacion[[g]], cache)
}

# ---- 9. E: calibration of the directional tests -----------------------------------------------------
filas <- list()
corr  <- list()
t200  <- LOCUS$region == "TSS200"
for (g in c("GSE239521", "GSE239520")) {
  ph2 <- evaluacion[[g]]$ph
  ok2 <- !is.na(ph2$malt) & !is.na(ph2$Epi) & !is.na(ph2$edad)
  d2  <- data.frame(y = ph2$malt[ok2], edad = ph2$edad[ok2],
                    sexo = droplevels(factor(ph2$gender[ok2])), Epi = ph2$Epi[ok2])
  Y  <- t(evaluacion[[g]]$M[LOCUS$cpg, ok2, drop = FALSE]) # n x 8
  X  <- model.matrix(~ y + ns(edad, 3) + sexo + ns(Epi, 4), d2)   # model of 01 and 02
  ec <- d2$edad - median(d2$edad)                          # age centered at the cohort median

  # magnitude in one number: mean M of TSS1500 minus mean M of TSS200 (predicted: higher if exposed)
  comp <- rowMeans(Y[, !t200]) - rowMeans(Y[, t200])
  fc <- lm.fit(X, comp)
  tc <- fc$coefficients["y"] / sqrt(sum(fc$residuals^2) / (nrow(X) - ncol(X)) * chol2inv(qr.R(fc$qr))[2, 2])

  # correlation among the eight probes (residuals of the model without exposure)
  Rr <- cor(lm.fit(X[, -2], Y)$residuals)
  corr[[g]] <- data.table(cohorte = g,
                          r_TSS200  = mean(Rr[t200, t200][upper.tri(diag(4))]),
                          r_TSS1500 = mean(Rr[!t200, !t200][upper.tri(diag(4))]),
                          r_entre   = mean(Rr[t200, !t200]),
                          var_primer_componente = eigen(Rr)$values[1] / 8)

  for (an in c("prediccion", "interaccion con la edad", "mitad menor", "mitad mayor")) {
    s  <- rep(TRUE, nrow(d2))                              # participants of this analysis
    Xa <- X
    columna <- "y"                                         # coefficient under test
    if (an == "interaccion con la edad") {
      Xa <- cbind(X, yi = d2$y * ec)
      columna <- "yi"
    }
    if (an %in% c("mitad menor", "mitad mayor")) {         # halves, simpler covariate terms (as 03)
      s  <- if (an == "mitad menor") d2$edad < median(d2$edad) else d2$edad >= median(d2$edad)
      fs <- if (length(unique(d2$sexo[s])) > 1) ~ y + ns(edad, 1) + ns(Epi, 2) + sexo else ~ y + ns(edad, 1) + ns(Epi, 2)
      Xa <- model.matrix(fs, d2[s, ])
    }
    Ya <- Y[s, , drop = FALSE]
    j  <- match(columna, colnames(Xa))
    k_nulo <- s_nulo <- rep(NA_real_, N_PERM_EVA)
    set.seed(42)
    for (b in 0:N_PERM_EVA) {                              # b = 0 is the observed data
      Xp <- Xa
      if (b > 0) {
        yp <- sample(Xa[, "y"])                            # exposure permuted, covariates fixed
        Xp[, "y"] <- yp
        if (columna == "yi") Xp[, "yi"] <- yp * ec
      }
      fb <- lm.fit(Xp, Ya)
      tb <- fb$coefficients[j, ] / sqrt(colSums(fb$residuals^2) / (nrow(Xp) - ncol(Xp)) * chol2inv(qr.R(fb$qr))[j, j])
      if (b == 0) {
        k_obs <- sum(sign(tb) == LOCUS$dir_pred)           # probes with the predicted sign
        s_obs <- sum(LOCUS$dir_pred * tb)                  # signed sum of t
      } else {
        k_nulo[b] <- sum(sign(tb) == LOCUS$dir_pred)
        s_nulo[b] <- sum(LOCUS$dir_pred * tb)
      }
    }
    filas[[length(filas) + 1]] <- data.table(
      cohorte = g, analisis = an, n = nrow(Xa), k = k_obs,
      p_binomial    = binom.test(k_obs, 8, 0.5, alternative = "greater")$p.value,
      p_perm_conteo = (1 + sum(k_nulo >= k_obs)) / (1 + N_PERM_EVA),
      suma_t        = s_obs,
      p_perm_suma   = (1 + sum(s_nulo >= s_obs)) / (1 + N_PERM_EVA),
      nulo_p_8de8   = mean(k_nulo == 8),
      nulo_p_7omas  = mean(k_nulo >= 7),
      t_compuesto          = if (an == "prediccion") tc else NA_real_,
      p_compuesto_una_cola = if (an == "prediccion") pt(-tc, nrow(X) - ncol(X)) else NA_real_)
  }
}
cal  <- rbindlist(filas)
corr <- rbindlist(corr)
for (v in setdiff(names(cal), c("cohorte", "analisis", "n", "k"))) set(cal, j = v, value = signif(cal[[v]], 3))
cat("\n=== Calibración de las pruebas direccionales ===\n")
print(cal)
cat("\n=== Correlación entre las ocho sondas ===\n")
print(corr[, .(cohorte, r_TSS200 = round(r_TSS200, 2), r_TSS1500 = round(r_TSS1500, 2),
               r_entre = round(r_entre, 2), var_primer_componente = round(var_primer_componente, 2))])
stopifnot(cal[cohorte == "GSE239521" & analisis == "prediccion"]$k == 7,    # as published
          cal[cohorte == "GSE239520" & analisis == "prediccion"]$k == 0)
fwrite(cal,  file.path(OUT, "F3_calibracion_direccional.csv"))
fwrite(corr, file.path(OUT, "F4_correlacion_sondas.csv"))

# ---- 10. Session ------------------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_06.txt"))
cat("\nListo: F1_familia_locus.csv, F2_familia_genoma.csv, F3_calibracion_direccional.csv, F4_correlacion_sondas.csv\n")
