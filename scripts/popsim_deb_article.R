# Població de Testudo hermanni: DEB (postes i envelliment) + supervivència de camp

# ---- 1. Taula de vida del DEB (edats 1-30) ----
# Supervivència acumulada (envelliment)
S_deb  <- c(1.00,1.00,1.00,1.00,0.99,0.99,0.99,0.99,0.98,0.97,0.97,0.96,0.95,0.94,0.93,
            0.92,0.91,0.89,0.88,0.86,0.84,0.82,0.80,0.77,0.75,0.72,0.70,0.67,0.64,0.61)
# Postes de cada any (DEB amb clutchsize = 3)
clutch <- c(rep(0, 15), 2,1,1,1,2,1,2,1,2,2,2,1,2,2,2)
EGGS   <- 3      # ous per posta (l'article dona 2,71)
MAXAGE <- 60     # edat màxima

# Supervivència anual per envelliment (de l'edat a-1 a l'edat a)
deb_ann <- rep(1, MAXAGE)
deb_ann[1:30] <- S_deb / c(1, S_deb[-30])
deb_ann[31:MAXAGE] <- (S_deb[30] / S_deb[25])^(1/5)

# Postes esperades per femella i edat
p_clutch <- rep(0, MAXAGE)
p_clutch[1:30] <- clutch
p_clutch[31:MAXAGE] <- mean(clutch[22:30])

# ---- 2. Supervivència de camp ----
field_schedule <- function(juv, juv_ages, imm = NA, imm_ages = integer(0), adult = 0.97) {
  s <- rep(adult, MAXAGE)
  s[juv_ages] <- juv
  if (length(imm_ages) > 0) s[imm_ages] <- imm
  s
}

schedules <- list(
  # Escenari principal: Taula 3 de Fernández-Chacón et al. (2011)
  "Article" = c(1, 0.45, 0.77, 0.68, 0.86, 0.88, rep(0.97, MAXAGE - 6)),
  # Escenaris del tutor, per comparar
  "Ebro A"  = field_schedule(0.858, 2:5),
  "Ebro B"  = field_schedule(0.68, 2:5, imm = 0.86, imm_ages = 6)
)

# A cada edat, el valor més baix entre camp i DEB
combine_survival <- function(field) {
  s <- pmin(field, deb_ann)
  s[1] <- 1      # el pas d'ou a 1 any es tracta a part (egg_surv)
  s
}

# ---- 3. Supervivència acumulada ----
edat <- 1:MAXAGE
l <- sapply(schedules, function(f) cumprod(combine_survival(f)))
print(round(data.frame(edat, l, check.names = FALSE)[c(1, 5, 10, 20, 30, 60), ], 3),
      row.names = FALSE)

# ---- 4. Una simulació amb atzar ----
run_sim <- function(seed, s_ann, egg_surv, years = 100, N0 = 50,
                    age_mean = 20, age_sd = 3) {
  set.seed(seed)
  ages <- pmin(pmax(round(rnorm(N0, age_mean, age_sd)), 1), 30)
  fem  <- runif(N0) < 0.5
  Fem  <- tabulate(ages[fem],  nbins = MAXAGE)
  Mas  <- tabulate(ages[!fem], nbins = MAXAGE)
  traj <- numeric(years + 1)
  traj[1] <- N0
  for (y in 1:years) {
    # fins a 2 postes per femella i any
    n_clutches <- rbinom(MAXAGE, 2 * Fem, p_clutch / 2)
    eggs       <- sum(n_clutches) * EGGS
    recruits   <- rbinom(1, eggs, egg_surv)
    newF <- c(0, rbinom(MAXAGE - 1, Fem[-MAXAGE], s_ann[-1]))
    newM <- c(0, rbinom(MAXAGE - 1, Mas[-MAXAGE], s_ann[-1]))
    f_rec   <- rbinom(1, recruits, 0.5)
    newF[1] <- f_rec
    newM[1] <- recruits - f_rec
    Fem <- newF; Mas <- newM
    traj[y + 1] <- sum(Fem) + sum(Mas)
  }
  traj
}

# ---- 5. Taxa de creixement (matriu de Leslie, només femelles) ----
lambda_leslie <- function(s_ann, egg_surv) {
  L <- matrix(0, MAXAGE, MAXAGE)
  L[1, ] <- p_clutch * EGGS * 0.5 * egg_surv
  for (a in 1:(MAXAGE - 1)) L[a + 1, a] <- s_ann[a + 1]
  max(Mod(eigen(L, only.values = TRUE)$values))
}

# Supervivència d'ou a 1 any necessària perquè lambda = 1
breakeven <- function(s_ann) {
  uniroot(function(es) lambda_leslie(s_ann, es) - 1, c(1e-6, 1), tol = 1e-8)$root
}

# ---- 6. Escenaris ----
egg_surv_values <- c(0.01, 0.05, 0.10, 0.20)
n_runs <- 10
years  <- 100

results <- list()
summary_tab <- data.frame()
for (sch in names(schedules)) {
  s <- combine_survival(schedules[[sch]])
  cat(sprintf("\n%s: equilibri (lambda = 1) = %.3f\n", sch, breakeven(s)))
  for (i in seq_along(egg_surv_values)) {
    es <- egg_surv_values[i]
    runs <- sapply(1:n_runs, function(k) run_sim(1000 * i + k, s, es, years = years))
    results[[paste(sch, es, sep = "|")]] <- runs
    fin <- runs[years + 1, ]
    summary_tab <- rbind(summary_tab, data.frame(
      escenari = sch, egg_surv = es, lambda = round(lambda_leslie(s, es), 3),
      N100_mediana = median(fin), extingides = sum(fin == 0)))
  }
}
print(summary_tab, row.names = FALSE)

# ---- 7. Gràfics ----
# Supervivència acumulada
par(mfrow = c(1, 1), mar = c(4.5, 4.5, 3, 1))
matplot(edat, l, type = "l", lty = 1, lwd = 2, ylim = c(0, 1),
        col = c("black", "steelblue", "firebrick"),
        xlab = "Edat (anys)", ylab = "Probabilitat d'arribar-hi")
legend("topright", legend = names(schedules),
       col = c("black", "steelblue", "firebrick"), lwd = 2)

# Mida de la població
cols <- c("#444444", "#b4553a", "#c08a2b", "#3a6ea5")
par(mfrow = c(1, 3))
for (sch in names(schedules)) {
  plot(NA, xlim = c(0, years), ylim = c(0.8, 3e4), log = "y",
       xlab = "Any", ylab = "Mida de la població (log)", main = sch)
  abline(h = 50, lty = 3)
  for (i in seq_along(egg_surv_values)) {
    runs <- results[[paste(sch, egg_surv_values[i], sep = "|")]]
    matlines(0:years, pmax(runs, 0.8), col = adjustcolor(cols[i], 0.25), lty = 1)
    lines(0:years, pmax(apply(runs, 1, median), 0.8), col = cols[i], lwd = 2.5)
  }
  legend("topleft", legend = paste0(egg_surv_values * 100, "%"), col = cols,
         lwd = 2.5, title = "Ou -> 1 any", bty = "n")
}
par(mfrow = c(1, 1))