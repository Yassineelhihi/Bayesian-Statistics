data(airquality)
x <- na.omit(airquality$Ozone)
n <- length(x)

summary(x)
mean(x)
var(x)

hist(x, breaks = 15, main = "Ozone observé", xlab = "ppb")
plot(x, type = "l", xlab = "Rang des jours observés", ylab = "Ozone (ppb)")

# ========================================================
# Approximer le posterior sur une grille
k <- 2
logpost <- function(theta, x, k = 2) {
  n <- length(x)
  -n * k * theta - k * sum(x) * exp(-theta) +
    dnorm(theta, mean = log(40), sd = 1, log = TRUE)
}

# Grille initiale (2000 points)
grid <- seq(log(1), log(250), length.out = 2000)
logw <- vapply(grid, logpost, numeric(1), x = x, k = k)
w <- exp(logw - max(logw))
w <- w / sum(w)

plot(grid, w, type = "l", xlab = "theta", ylab = "Poids normalisés")

mu_grid <- exp(grid)
cw <- cumsum(w)

# Résumés sur la grille initiale
E_mu <- sum(w * mu_grid)
prob_50 <- sum(w[mu_grid > 50])
ic_95 <- c(mu_grid[which(cw >= 0.025)[1]], mu_grid[which(cw >= 0.975)[1]])

c(E_mu = E_mu, prob_50 = prob_50, ic_low = ic_95[1], ic_high = ic_95[2])

# Grille 2 fois plus fine (4000 points)
grid2 <- seq(log(1), log(250), length.out = 4000)
logw2 <- vapply(grid2, logpost, numeric(1), x = x, k = k)
w2 <- exp(logw2 - max(logw2))
w2 <- w2 / sum(w2)

mu_grid2 <- exp(grid2)
cw2 <- cumsum(w2)

c(E_mu = sum(w2 * mu_grid2),
  prob_50 = sum(w2[mu_grid2 > 50]),
  ic_low = mu_grid2[which(cw2 >= 0.025)[1]],
  ic_high = mu_grid2[which(cw2 >= 0.975)[1]])

# ===================================================
# Programmer Metropolis-Hastings
mh <- function(S, init, sigma, x, k = 2) {
  chaine <- numeric(S)
  chaine[1] <- init
  accepte <- 0L
  
  for (s in 2:S) {
    candidat <- rnorm(1, mean = chaine[s - 1], sd = sigma)
    logA <- logpost(candidat, x, k) - logpost(chaine[s - 1], x, k)
    
    if (log(runif(1)) < min(0, logA)) {
      chaine[s] <- candidat      
      accepte <- accepte + 1L
    } else {
      chaine[s] <- chaine[s - 1] 
    }
  }
  
  list(chaine = chaine, taux = accepte / (S - 1))
}

set.seed(2026)
res <- mh(S = 15000, init = log(40), sigma = 0.15, x = x)
res$taux
plot(res$chaine, type = "l", xlab = "Itération", ylab = "theta")

#comparez les valeurs de sigma
sigmas <- c(0.005, 0.15, 1.5)
res_list <- vector("list", length(sigmas))

par(mfrow = c(2, 3), mar = c(4, 4, 3, 1))

#Simulation et affichage des 3 traceplots
for (i in seq_along(sigmas)) {
  set.seed(2026)
  res_list[[i]] <- mh(S = 15000, init = log(40), sigma = sigmas[i], x = x)
  
  plot(res_list[[i]]$chaine, type = "l",
       main = paste0("Traceplot (sigma = ", sigmas[i], ")"),
       xlab = "Itération", ylab = "theta")
}

#Affichage des 3 fonctions d'autocorrélation (ACF) après burn-in de 3000
for (i in seq_along(sigmas)) {
  post_i <- res_list[[i]]$chaine[-(1:3000)]
  acf(post_i, lag.max = 50,
      main = paste0("ACF (sigma = ", sigmas[i], ")"))
}

# Réinitialiser la disposition graphique par défaut
par(mfrow = c(1, 1))

# Afficher le récapitulatif des taux d'acceptation
taux_accept <- sapply(res_list, function(r) r$taux)
names(taux_accept) <- paste0("sigma_", sigmas)
round(taux_accept, 4)

#====================================================
# Suppression du burn-in (3000 premières itérations)
post = res$chaine[-(1:3000)]
mean(exp(post))
mean(exp(post) > 50)
acf(post)

# ==============================================
# Chaînes multiples et prédiction a posteriori
starts = log(c(5, 20, 80, 200))
set.seed(1234)
chains = lapply(starts, function(z) mh(15000, z, 0.15, x)$chaine)
matplot(do.call(cbind, chains), type = "l", lty = 1,
        xlab = "Iteration", ylab = "theta")

library(coda)
objets = mcmc.list(lapply(chains, function(z) mcmc(z[-(1:3000)])))
gelman.diag(objets)
effectiveSize(objets)

# Prédiction a posteriori 
set.seed(99)
theta_s <- sample(post, 5000, replace = TRUE)
xrep <- rgamma(5000, shape = 2, rate = 2 / exp(theta_s))

hist(xrep, breaks = 20, main = "Prédiction a posteriori", xlab = "ppb")
mean(x > 100)
mean(xrep > 100)


#comparaison avec les valeurs initials
# Prédiction a posteriori
set.seed(99)
theta_s <- sample(post, 5000, replace = TRUE)
xrep <- rgamma(5000, shape = 2, rate = 2 / exp(theta_s))

# Proportions dépassant 100 ppb
prop_obs <- mean(x > 100)
prop_rep <- mean(xrep > 100)

# Grille commune pour des classes identiques
grille_x <- seq(0, max(c(x, xrep)) + 10, by = 10)

# Affichage côte à côte (1 ligne, 2 colonnes)
par(mfrow = c(1, 2), mar = c(4.5, 4, 3.5, 1))

# 1. Histogramme des observations
hist(x, breaks = grille_x, freq = FALSE, ylim = c(0, 0.022),
     col = "steelblue", border = "white",
     main = paste0("Observations (P(X > 100) = ", round(prop_obs * 100, 2), "%)"),
     xlab = "Ozone (ppb)", ylab = "Densité")
abline(v = 100, col = "red", lwd = 2, lty = 2)

# 2. Histogramme des prédictions
hist(xrep, breaks = grille_x, freq = FALSE, ylim = c(0, 0.022),
     col = "darkorange", border = "white",
     main = paste0("Prédictions (P(X > 100) = ", round(prop_rep * 100, 2), "%)"),
     xlab = "Ozone (ppb)", ylab = "Densité")
abline(v = 100, col = "red", lwd = 2, lty = 2)

# Réinitialiser la fenêtre graphique
par(mfrow = c(1, 1))