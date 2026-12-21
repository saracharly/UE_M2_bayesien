# Ne pas faire plus que GLMM avec une variable explicative ou deux et une effet aleatoire sur l'intercept. 
# Pas d'effet aleatoire sur la pente.
# script R + pdf rapport , ou fichier R makdown possible
# attention à bien centrer réduire la variable explicative.
# Verifier la convergence, R hat, n iteration efficace >400
# transformer en numeric la variables aléatoire pour le codage
# 
set.seed(2024)

### Packages 
library(ggplot2)
library(dplyr)
library(R2jags)

### Importation des données 
setwd("/home/sarao/M2.S7/bayesien/projets/projet4/")
data <- read.csv("tetras.csv", header = TRUE, sep = ";")

### Refaire la figure 4.a de l'article avec les estimateurs du tableau 2 de l'article
data$portees<-data$jeunes/data$poules
plot(data$NAOdjfm ,data$portees , ylim= c(0.5,2.5) , xlim = c(-1.5,2),ylab = "nb jeunes/ nb poules", xlab = "NAO hiver", main = "NAO hiver en fonction du nombre de jeunes par poule")
a <- 0.684; b <- 0.055; c <- -0.069; a2 <- 0.407; a3 <- 0.3 ; a4 <- 0.57
curve(exp(a + b * x + c * x^2), add = TRUE, col = "red", lwd = 2)
curve(exp(a2 + b * x + c * x^2), add = TRUE, col = "red", lwd = 2, lty = 2)
curve(exp(a3 + b * x + c * x^2), add = TRUE, col = "red", lwd = 2, lty = 3)
curve(exp(a4 + b * x + c * x^2), add = TRUE, col = "red", lwd = 2, lty = 4)
######## 1. Description des données #######

### Statistiques descriptives
summary(data)
var(data$NAOdjfm, na.rm = TRUE) # variance de NAO hiver
var(data$jeunes, na.rm = TRUE) # variance du nombre de jeunes : 329 (moy = 18.8)
var(data$poules, na.rm = TRUE) # variance du nombre de poules : 100 (moy = 12.56)
sort(unique(data$site)) # il y a 58 sites 
data %>%
  group_by(region) %>%
  summarise(nb_sites = n_distinct(site))
# nombre de poussin par nombre de poule
mean(data$jeunes/data$poules, na.rm = TRUE) # moyenne du nombre de jeunes par poule
var(data$jeunes/data$poules, na.rm = TRUE) # variance du nombre de jeunes par poule

### Figures
#  NAOdjfm en fonction des années
ggplot(data, aes(x = annee, y = NAOdjfm)) +
  geom_line() +
  geom_point() +
  xlab("Année") +
  ylab("NAO hiver") +
  theme_minimal()
# Histogramme du nombre de jeunes par poule
hist(data$portees, xlab = "nb jeunes/ nb poules", main = "Histogramme du nombre de jeunes par poule", col = "lightblue" ) 

### Bonus : Modèle linéaire de NAO en fonction des années
data$annee<-data$annee - min(data$annee) # on centre les années pour que le modèle converge mieux
NAO_an <- lm(NAOdjfm ~ annee , data = data) # régression linéaire de NAO en fonction des années
summary(NAO_an) # le coefficient de la régression est négatif
# verification du modèle :
par(mfrow = c(2, 2))
plot(NAO_an) 
par(mfrow = c(1, 1))
### Mettre au bon format les données !!!
str(data)
data$region<-as.factor(data$region) # région en facteur
data$region_id<-as.numeric(data$region) # région en numérique (1 à 4)
data$site<-as.factor(data$site) # site facteur
data$site<-as.numeric(data$site) # site numérique (1 à 58)
# centrer reduire NAO
mean_NAO <- mean(data$NAOdjfm, na.rm = TRUE)
sd_NAO <- sd(data$NAOdjfm, na.rm = TRUE)
data$NAO_CR<-(data$NAOdjfm - mean_NAO) / sd_NAO
hist(data$NAO_CR, xlab = "NAO hiver centré réduit", main = "Histogramme de NAO hiver centré réduit", col = "lightblue" )

########## 2. Ajustement d'un modèle simple ##################
# Modèle mixte de poisson avec NAO en effet fixe et site en effet aléatoire sur l'intercept
mod_simple <- function(){
  # likelihood
  for(i in 1:n){
    y[i] ~ dpois(lambda[i])
    log(lambda[i]) <- log(poule[i]) + a[site[i]] + b * x[i] 
  } 
  for (j in 1:nbsite){
    a[j] ~ dnorm(mu.a, tau.a)
  } 
  # priors
  b ~ dnorm(0, 1/1.5^2)
  mu.a ~ dnorm(0, 1/1.5^2)
  tau.a <- 1 / (sd.a * sd.a)
  sd.a ~ dunif(0, 100)
}

# data
datax <- list(n = nrow(data),
              y = data$jeunes,
              x = data$NAO_CR, # attention à bien centrer et réduire auparavant
              site = data$site,
              nbsite = 58,
              poule = data$poules)

# initial values
init1 <- list(mu.a = -0.5, b = -0.5, sd.a = 0.5)
init2 <- list(mu.a = 0.5, b = 0.5, sd.a = 1.5)
inits <- list(init1,init2) 

# parameters to monitor
params <- c("mu.a", "sd.a", "b")

# call jags to fit model
mod_simple_fit <- jags(data = datax,
                       inits = inits,
                       parameters.to.save = params,
                       model.file = mod_simple,
                       n.chains = 2,
                       n.iter = 5000,
                       n.burnin = 2500,
                       n.thin = 1)
mod_simple_fit # Verifier Rhat ~1 et n.eff > 400 ; regarder les paramètres (mu.vect + IC); regarder DIC

# traceplot
traceplot(mod_simple_fit)

##############################################
########## COMPARAISON DE MODÈLES ############
##############################################

########## 3.a Ajustement d'un modèle avec l'effet quadratique  ##################
# Modèle mixte de poisson avec NAO en effet fixe quadratique et site en effet aléatoire sur l'intercept
mod_NAO2 <- function(){
  # likelihood
  for(i in 1:n){
    y[i] ~ dpois(lambda[i])
    log(lambda[i]) <- log(poule[i]) + a[site[i]] + b * x[i] + c * x[i] * x[i]
  } 
  for (j in 1:nbsite){
    a[j] ~ dnorm(mu.a, tau.a)
  } 
  # priors
  c ~ dnorm(0, 1/1.5^2)
  b ~ dnorm(0, 1/1.5^2)
  mu.a ~ dnorm(0, 1/1.5^2)
  tau.a <- 1 / (sd.a * sd.a)
  sd.a ~ dunif(0, 100)
}

# data
datax <- list(n = nrow(data),
              y = data$jeunes,
              x = data$NAO_CR, # attention à bien centrer et réduire auparavant
              site = data$site,
              nbsite = 58,
              poule = data$poules)

# initial values
init1 <- list(mu.a = -0.5, b = -0.5, c = -0.5)  # volontairement on a pas mis les parametres initiaux sd.a pour voir si le modele converge vers la bonne valeur.
init2 <- list(mu.a = 0.5, b = 0.5, c = -0.5)
inits <- list(init1,init2) 

# parameters to monitor
params <- c("mu.a", "sd.a", "b", "c" )

# call jags to fit model
mod_NAO2_fit <- jags(data = datax,
                       inits = inits,
                       parameters.to.save = params,
                       model.file = mod_NAO2,
                       n.chains = 2,
                       n.iter = 5000,
                       n.burnin = 2500,
                       n.thin = 1)
mod_NAO2_fit # Verifier Rhat ~1 et n.eff > 400 ; regarder les paramètres (mu.vect + IC)

# traceplot
traceplot(mod_NAO2_fit)

################################ 3. Modèle avec sites inclus dans régions et NAO quadratique ##########################
region_site <- data %>%
  distinct(site, region_id) %>%
  arrange(site) %>%
  pull(region_id)
length(region_site)  # doit valoir 58 (un site = une seule région)

mod_nested <- function(){
  # likelihood
  for(i in 1:n){
    y[i] ~ dpois(lambda[i])
    log(lambda[i]) <- log(poule[i]) + a[site[i]] + b * x[i] + c * x[i] * x[i]
  }
  # effet site aléatoire, niché dans la région
  for (j in 1:nbsite){
    a[j] ~ dnorm(mu.a[region_site[j]], tau.a)
  }
  # une moyenne par région
  for (k in 1:nbregion){
    mu.a[k] ~ dnorm(0, 1/1.5^2)
  }
  # priors
  b ~ dnorm(0, 1/1.5^2)
  c ~ dnorm(0, 1/1.5^2)
  tau.a <- 1 / (sd.a * sd.a)
  sd.a ~ dunif(0, 100)
}

datax3 <- list(n = nrow(data),
               y = data$jeunes,
               x = data$NAO_CR,
               site = data$site,
               nbsite = 58,
               region_site = region_site,
               nbregion = 4,
               poule = data$poules)

init1 <- list(mu.a = rep(-0.5, 4), b = -0.5, c = -0.5, sd.a = 0.5)
init2 <- list(mu.a = rep(0.5, 4),  b = 0.5,  c = 0.5,  sd.a = 1.5)
inits <- list(init1,init2) 

params <- c("mu.a", "sd.a", "b", "c")

# call jags to fit model
mod_nested_fit <- jags(data = datax3,
                            inits = inits,
                            parameters.to.save = params,
                            model.file = mod_nested,
                            n.chains = 2,
                            n.iter = 10000,
                            n.burnin = 2500,
                            n.thin = 1)
mod_nested_fit # Verifier Rhat ~1 et n.eff > 400 ; regarder les paramètres (mu.vect + IC)

# traceplot
traceplot(mod_nested_fit)

############# Obtenir les DIC des modèles ############


####################### 4. Obtenir les estimations des paramètres du meilleur modèle #######################
# Le modèle ayant le DIC le plus bas est celui avec l'effet quadratique du NAO mais sans l'effet région.
# compute posterior mean
apply(mod_NAO2_fit$BUGSoutput$sims.matrix, 2, mean)

# compute posterior sd
apply(mod_NAO2_fit$BUGSoutput$sims.matrix, 2, sd)

# compute credible intervals
apply(mod_NAO2_fit$BUGSoutput$sims.matrix, 2, quantile, probs = c(2.5, 97.5)/100)

# have a look to posterior distributions

hist(mod_NAO2_fit$BUGSoutput$sims.matrix[,"mu.a"])
hist(mod_NAO2_fit$BUGSoutput$sims.matrix[,"sd.a"])
#
par(mfrow = c(1, 2))
hist(mod_NAO2_fit$BUGSoutput$sims.matrix[,"b"])
abline(v = 0.055, col = "red", lwd = 2)
hist(mod_NAO2_fit$BUGSoutput$sims.matrix[,"c"])
abline(v = -0.069, col = "red", lwd = 2)

par(mfrow = c(1, 1))

plot(data$NAOdjfm ,data$portees ,ylab = "nb jeunes par poules", ylim= c(0.5,3), xlab = "NAO hiver centré-réduit", main = "NAO hiver en fonction du nombre de jeunes par poule")
a <- 0.55; b <- 0.014; c <- -0.053;
curve(exp(a + b * x + c * x^2), add = TRUE, col = "red", lwd = 2)

# test shapiro sur NAO
shapiro.test(data$NAOdjfm) # p-value = 0.0001 < 0.05 donc on rejette H0 : NAO n'est pas normalement distribué

############################ 5. Comparaison avec l'article ##########################
# Estimateurs article : a <- 0.684; b <- 0.055; c <- -0.069; a2 <- 0.407; a3 <- 0.3 ; a4 <- 0.57
## Figure de l'article ##
plot(data$NAOdjfm ,data$portees , ylim= c(0.5,2.5) , xlim = c(-1.5,2),ylab = "nb jeunes/ nb poules", xlab = "NAO hiver", main = "NAO hiver en fonction du nombre de jeunes par poule")

# Estimations du modèle nested
mu <- as.numeric(mod_nested_fit$BUGSoutput$mean$mu.a)
a <- mu[4]; a2 <- mu[2]; a3 <- mu[3]; a4 <- mu[1]
b <- as.numeric(mod_nested_fit$BUGSoutput$mean$b)
c <- as.numeric(mod_nested_fit$BUGSoutput$mean$c)

# Centrage-réduction, comme pour les données du modèle
z <- function(x) (x - mean_NAO) / sd_NAO

curve(exp(a  + b * z(x) + c * z(x)^2), add = TRUE, col = "red", lwd = 2)
curve(exp(a2 + b * z(x) + c * z(x)^2), add = TRUE, col = "red", lwd = 2, lty = 2)
curve(exp(a3 + b * z(x) + c * z(x)^2), add = TRUE, col = "red", lwd = 2, lty = 3)
curve(exp(a4 + b * z(x) + c * z(x)^2), add = TRUE, col = "red", lwd = 2, lty = 4)
legend("topright", legend = levels(data$region),
       col = "red", lwd = 1.5, lty = 1:4,
       cex = 0.8,       # taille de la légende
       bg = "white")    # fond blanc de la légende

#
par(mfrow = c(2, 2))
hist(mod_nested_fit$BUGSoutput$sims.matrix[,"mu.a[4]"], main = "Pré-Alpes", xlab = "", ylab = "")
abline(v = 0.684, col = "red", lwd = 2)
hist(mod_nested_fit$BUGSoutput$sims.matrix[,"mu.a[2]"], main = "Alpes du Nord", xlab = "", ylab = "")
abline(v = 0.407, col = "red", lwd = 2)
hist(mod_nested_fit$BUGSoutput$sims.matrix[,"mu.a[3]"], main = "Alpes du Sud", xlab = "", ylab = "")
abline(v = 0.3, col = "red", lwd = 2)
hist(mod_nested_fit$BUGSoutput$sims.matrix[,"mu.a[1]"], main = "Alpes intérieures", xlab = "", ylab = "")
abline(v = 0.57, col = "red", lwd = 2)
