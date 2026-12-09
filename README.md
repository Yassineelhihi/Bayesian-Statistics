# Modélisation Bayésienne de la Concentration d'Ozone : Approche Non Conjuguée & Algorithme de Metropolis-Hastings

## Présentation et Objectif du Projet

Ce projet met en œuvre une démarche complète de **statistique bayésienne appliquée** sur le jeu de données environnemental `airquality` (mesures quotidiennes de concentration d'ozone à New York, mai–septembre 1973). 

L'objectif principal est de dépasser le cadre scolaire des modèles mathématiques « idéaux » pour aborder les contraintes réelles de la modélisation statistique :
1. **Adapter la vraisemblance à la nature des données :** modéliser des concentrations strictement positives et fortement asymétriques à droite (pics de pollution) via une **loi Gamma**, plutôt qu'une loi Normale inadaptée.
2. **Gérer l'absence de solution analytique (Non-conjugaison) :** implémenter et diagnostiquer un algorithme **MCMC (Markov Chain Monte Carlo) de Metropolis-Hastings** à partir de zéro (sans boîte noire) pour approximer une loi *a posteriori* impossible à calculer algébriquement.
3. **Évaluer la qualité de l'inférence et la critique du modèle :** valider la convergence des chaînes (diagnostiques graphiques, ESS, critère de Gelman-Rubin $\hat{R}$) et confronter les prédictions du modèle aux observations réelles (*Posterior Predictive Check*).

---

## Pourquoi dépasser le modèle bayésien conjugué ?

Dans une approche bayésienne classique dite **conjuguée** (ex. modèle Normale-Normale ou Bêta-Binomiale), le choix de la loi *a priori* est dicté par une contrainte mathématique : il faut que la loi *a posteriori* appartienne à la même famille de distributions que le *prior*.

| Critère | Approche Bayésienne Simple (Conjuguée) | Approche de ce Projet (Non Conjuguée + MCMC) |
| :--- | :--- | :--- |
| **Choix des lois** | Contraint par l'algèbre (ex: loi Normale pour la vraisemblance et le *prior*). | **Guidé par le métier et les données** : loi Gamma pour les données positives/asymétriques et *prior* Log-Normal pour l'échelle du paramètre. |
| **Loi *a posteriori*** | Forme analytique exacte et connue (formules fermées pour la moyenne et la variance). | **Pas de forme fermée** : le noyau mélange des termes linéaires, exponentiels et quadratiques. L'intégrale de normalisation $Z = \int q(\theta)d\theta$ est intraitable. |
| **Méthode de calcul** | Calcul direct immédiat. | **Simulation stochastique (Metropolis-Hastings)** : exploration de l'espace des paramètres grâce à l'annulation de la constante $Z$ dans les rapports de densité. |
| **Enjeu principal** | Rapidité et exactitude théorique. | **Diagnostic de convergence** (taux d'acceptation, autocorrélation, *burn-in*, multi-chaînes) pour garantir la fiabilité de l'approximation. |

---

## Formulation Mathématique du Modèle

* **Données ($x_i$) :** Concentrations quotidiennes d'ozone en ppb ($n = 116$ observations valides après nettoyage des valeurs manquantes `NA`).
* **Vraisemblance (Loi Gamma à forme fixée $k=2$) :**
  $$x_i \mid \mu \sim \text{Gamma}\left(k = 2, \text{rate} = \frac{k}{\mu}\right)$$
  où $\mu > 0$ représente la concentration moyenne et impose un écart-type proportionnel à la moyenne ($\text{sd}(X_i \mid \mu) = \mu / \sqrt{2}$).
* **Prior faiblement informatif sur l'échelle logarithmique ($\theta = \log \mu$) :**
  $$\theta \sim \mathcal{N}(\log(40), 1^2)$$
  Ce choix centre la croyance *a priori* autour d'une médiane de $40\text{ ppb}$ tout en couvrant un large spectre plausible à $95\%$ : $[5.63\,;\, 283.9]\text{ ppb}$.
* **Log-posterior (à une constante additive près) :**
  $$\log q(\theta) = -nk\theta - ke^{-\theta}\sum_{i=1}^n x_i - \frac{(\theta - \log 40)^2}{2} + C$$

---

## Méthodologie et Étapes de Réalisation

### 1. Analyse Exploratoire des Données (EDA)
* Mise en évidence de l'asymétrie à droite ($\bar{x} \approx 42.13\text{ ppb}$, étendue de $1$ à $168\text{ ppb}$), disqualifiant la loi Normale.
* Identification d'une autocorrélation temporelle (épisodes de pollution consécutifs) et réflexion sur le biais potentiel lié à la suppression des valeurs manquantes (`na.omit()`).

### 2. Approximation de Référence sur Grille
* Discrétisation fine de l'espace des paramètres et utilisation de l'astuce numérique `logw - max(logw)` pour éviter l'erreur d'*underflow* lors du passage à l'exponentielle.
* Obtention d'une référence exacte : $\mathbb{E}(\mu \mid x) \approx 42.30\text{ ppb}$, intervalle de crédibilité à $95\%$ : $[37.17\,;\, 48.06]\text{ ppb}$.

### 3. Implémentation de l'Algorithme Metropolis-Hastings (Random Walk)
* Développement en `R` d'un échantillonneur à marche aléatoire gaussienne $\theta^* \mid \theta^{(s)} \sim \mathcal{N}(\theta^{(s)}, \sigma^2)$.
* **Calibration du pas de proposition ($\sigma$) :**
  * $\sigma = 0.005$ : taux d'acceptation de $97.8\%$, exploration trop lente et très forte autocorrélation.
  * $\sigma = 1.5$ : taux d'acceptation de $5.6\%$, nombreux rejets et longs plateaux stationnaires.
  * **$\sigma = 0.15$ (retenu) :** compromis optimal avec un taux d'acceptation de **$45.3\%$**, mélange rapide (*mixing*) et décroissance rapide de l'ACF.

### 4. Diagnostics de Convergence Multi-Chaînes
* Suppression d'une période de chauffe (*burn-in*) de $3\,000$ itérations sur $15\,000$.
* Lancement de **4 chaînes parallèles** depuis des points de départ très dispersés : $\log(5), \log(20), \log(80), \log(200)$.
* Validation formelle via le critère de **Gelman-Rubin ($\hat{R} = 1.00 < 1.01$)** et calcul de la taille d'échantillon effective (**$\text{ESS} \approx 10\,613$**).

### 5. Validation Prédictive (*Posterior Predictive Check*) et Limites
* Simulation de $5\,000$ nouvelles observations à partir de la loi prédictive *a posteriori*.
* **Constat critique :** Le modèle reproduit bien la tendance centrale ($\mathbb{E}(\mu \mid x) \approx 42.28\text{ ppb}$), mais **sous-estime légèrement la fréquence des pics extrêmes** ($P(X_{\text{pred}} > 100) = 4.98\%$ contre $6.03\%$ observés dans la réalité).
* **Conclusion méthodologique :** L'algorithme MCMC ayant parfaitement convergé, cet écart ne vient pas du nombre d'itérations mais des hypothèses structurelles du modèle ($k=2$ fixé et absence de covariables).

---

## Pistes d'Amélioration

Pour prolonger ce projet vers une modélisation environnementale plus réaliste :
1. **Estimer conjointement $(k, \mu)$ :** Relâcher la contrainte $k=2$ en introduisant un *prior* sur le paramètre de forme (impliquant un Metropolis-Hastings en dimension 2 ou Metropolis-within-Gibbs).
2. **Intégrer des covariables météorologiques (Régression Gamma Bayésienne) :** Modéliser $\log(\mu_i)$ en fonction de la température, du vent et de l'ensoleillement présents dans le dataset `airquality` pour expliquer la dynamique des pics de pollution.

---

## Technologies Utilisées

* **Langage :** `R`
* **Packages :** `coda` (calcul de l'ESS et du diagnostic de Gelman-Rubin $\hat{R}$), fonctions natives `stats` et `graphics`.

---

## 👤 Auteur

**Yassine EL HIHI** 
