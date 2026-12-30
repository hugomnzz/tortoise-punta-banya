# =============================================================================
# Stochastic age-structured population simulation for Testudo hermanni
# NicheMapR/DEB life table (growth, reproduction, ageing survival) combined
# with field survival estimates from the Ebro Delta population.
#
# Annual survival from age a-1 to a = min(field estimate, DEB ageing survival).
# Field estimates already include senescence for the ages they cover, so the
# DEB ageing term only takes over once it becomes more limiting (older ages).
#
# Base R only - no packages needed.
# =============================================================================

# ---- 1. DEB life table (ages 1-30) ----------------------------------------- (envelliment i postes a cada edat.)
# Cumulative survivorship and clutches per year from the NicheMapR/DEB output
S_deb  <- c(1.00,1.00,1.00,1.00,0.99,0.99,0.99,0.99,0.98,0.97,0.97,0.96,0.95,0.94,0.93,
            0.92,0.91,0.89,0.88,0.86,0.84,0.82,0.80,0.77,0.75,0.72,0.70,0.67,0.64,0.61)
clutch <- c(rep(0, 16), 1,0,1,1,0,1,1,0,1,1,1,0,1,1)
EGGS   <- 7     # eggs per clutch (DEB)
MAXAGE <- 60    # maximum age tracked

# All age-indexed vectors below have length MAXAGE; element [a] refers to age a.
# deb_ann[a] = probability of surviving from age a-1 to age a (DEB ageing only)
deb_ann <- rep(1, MAXAGE)
deb_ann[1:30] <- S_deb / c(1, S_deb[-30])
deb_ann[31:MAXAGE] <- (S_deb[30] / S_deb[25])^(1/5)   # extend with mean of ages 25-30

# probability that a female of age a lays a clutch
p_clutch <- rep(0, MAXAGE)
p_clutch[1:30] <- clutch
p_clutch[31:MAXAGE] <- mean(clutch[22:30])            # clutch frequency ages 22-30 (7/9)

# ---- 2. Ebro Delta field survival schedules --------------------------------- (prepara dos escenaris, Ebro A (juvenils sobreviuen més) i Ebro B (sobreviuen menys). 
                                                                                #A cada edat es queda amb el valor més baix entre el camp i el DEB.)
# s[a] = annual survival from age a-1 to a (a >= 2; egg -> age 1 is egg_surv)
field_schedule <- function(juv, juv_ages, imm = NA, imm_ages = integer(0), adult = 0.97) {
  s <- rep(adult, MAXAGE)
  s[juv_ages] <- juv
  if (length(imm_ages) > 0) s[imm_ages] <- imm
  s
}

schedules <- list(
  # A: wild-born young 0.858 (Bertolero et al. 2018) until age 5,
  #    then adults 0.97 (Fernandez-Chacon et al. 2011)
  "Ebro A" = field_schedule(0.858, 2:5),
  # B: lower juvenile survival 0.68 until age 5, 0.86 for age 5->6, then 0.97
  "Ebro B" = field_schedule(0.68, 2:5, imm = 0.86, imm_ages = 6)
)

combine_survival <- function(field) {
  s <- pmin(field, deb_ann)
  s[1] <- 1   # egg -> age-1 survival is handled separately by egg_surv
  s
}

# ---- 3. One stochastic run --------------------------------------------------
# Returns total population size for years 0..years
run_sim <- function(seed, s_ann, egg_surv, years = 100, N0 = 50,
                    age_mean = 20, age_sd = 3) {
  set.seed(seed)
  ages <- pmin(pmax(round(rnorm(N0, age_mean, age_sd)), 1), 30)
  fem  <- runif(N0) < 0.5                         # 50:50 sex ratio
  F <- tabulate(ages[fem],  nbins = MAXAGE)       # females by age
  M <- tabulate(ages[!fem], nbins = MAXAGE)       # males by age
  traj <- numeric(years + 1)
  traj[1] <- sum(F) + sum(M)
  for (y in 1:years) {
    # reproduction by current females
    n_clutches <- rbinom(MAXAGE, F, p_clutch)
    eggs       <- sum(n_clutches) * EGGS
    recruits   <- rbinom(1, eggs, egg_surv)       # eggs surviving to age 1
    # survival + ageing (animals at MAXAGE die)
    newF <- c(0, rbinom(MAXAGE - 1, F[-MAXAGE], s_ann[-1]))
    newM <- c(0, rbinom(MAXAGE - 1, M[-MAXAGE], s_ann[-1]))
    # add recruits at age 1
    f_rec   <- rbinom(1, recruits, 0.5)
    newF[1] <- f_rec
    newM[1] <- recruits - f_rec
    F <- newF; M <- newM
    traj[y + 1] <- sum(F) + sum(M)
  }
  traj
}

# ---- 4. Deterministic growth rate (female-only Leslie matrix) ---------------
lambda_leslie <- function(s_ann, egg_surv) {
  L <- matrix(0, MAXAGE, MAXAGE)
  L[1, ] <- p_clutch * EGGS * 0.5 * egg_surv
  for (a in 1:(MAXAGE - 1)) L[a + 1, a] <- s_ann[a + 1]
  max(Mod(eigen(L, only.values = TRUE)$values))
}

# egg -> age-1 survival at which lambda = 1
breakeven <- function(s_ann) {
  uniroot(function(es) lambda_leslie(s_ann, es) - 1, c(1e-6, 1), tol = 1e-8)$root
}

# ---- 5. Run scenarios -------------------------------------------------------
egg_surv_values <- c(0.01, 0.05, 0.10, 0.20)   # egg -> age-1 survival scenarios
n_runs <- 10
years  <- 100

results <- list()
summary_tab <- data.frame()
for (sch in names(schedules)) {
  s <- combine_survival(schedules[[sch]])
  cat(sprintf("\n%s: survival age 1->17 = %.3f, break-even egg->age-1 survival = %.3f\n",
              sch, prod(s[2:17]), breakeven(s)))
  for (i in seq_along(egg_surv_values)) {
    es <- egg_surv_values[i]
    runs <- sapply(1:n_runs, function(k) run_sim(1000 * i + k, s, es, years = years))
    results[[paste(sch, es, sep = "|")]] <- runs   # matrix: (years+1) x n_runs
    fin <- runs[years + 1, ]
    summary_tab <- rbind(summary_tab, data.frame(
      schedule = sch, egg_surv = es, lambda = round(lambda_leslie(s, es), 3),
      N100_median = median(fin), N100_min = min(fin), N100_max = max(fin),
      n_extinct = sum(fin == 0)))
  }
}
print(summary_tab, row.names = FALSE)

# ---- 6. Plot ----------------------------------------------------------------
cols <- c("0.01" = "#444444", "0.05" = "#b4553a", "0.1" = "#c08a2b", "0.2" = "#3a6ea5")
png("ebro_simulations_R.png", width = 1650, height = 650, res = 150)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3, 1))
yr <- 0:years
for (sch in names(schedules)) {
  plot(NA, xlim = c(0, years), ylim = c(0.8, 3e4), log = "y",
       xlab = "Year", ylab = "Population size (log; 0 shown at bottom)", main = sch)
  abline(h = 50, lty = 3)
  for (es in egg_surv_values) {
    runs <- results[[paste(sch, es, sep = "|")]]
    col  <- cols[as.character(es)]
    matlines(yr, pmax(runs, 0.8), col = adjustcolor(col, 0.25), lty = 1, lwd = 0.8)
    lines(yr, pmax(apply(runs, 1, median), 0.8), col = col, lwd = 2.5)
  }
  legend("topleft", legend = paste0(egg_surv_values * 100, "%"), col = cols, lwd = 2.5,
         title = "Egg -> age-1 survival", bty = "n", cex = 0.8)
}
dev.off()

#Explicació script curta de com ho he entés: Primer calculem la supervivència anual a cada edat, agafant el valor mínim entre el camp i el DEB. 
#Amb això i la reproducció, calculem λ i fem simulacions en dos escenaris, Ebro A (més supervivència juvenil) i Ebro B (menys), 
#provant diferents percentatges d'ous que arriben a 1 any i veiem com evolucionen les poblacions.

# ---- 7. Supervivència acumulada per edats ----
edat <- 1:MAXAGE

# cumprod -> multiplica cada any per tots els anteriors
l_A <- cumprod(combine_survival(schedules[["Ebro A"]]))
l_B <- cumprod(combine_survival(schedules[["Ebro B"]]))

# Taula amb algunes edats
data.frame(edat, l_A, l_B)[c(1, 5, 10, 20, 30, 60), ]

# Gràfic on es veuen diferències entre Ebro A i B (es veu una caiguda molt gran en la)
par(mfrow = c(1, 1))
plot(edat, l_A, type = "l", lwd = 2, ylim = c(0, 1), col = "#3a6ea5",
     xlab = "Edat (anys)", ylab = "Probabilitat d'arribar-hi")
lines(edat, l_B, lwd = 2, col = "#b4553a")
legend("topright", legend = c("Ebro A", "Ebro B"),
       col = c("#3a6ea5", "#b4553a"), lwd = 2)
