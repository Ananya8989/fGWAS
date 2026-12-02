#Binary trait, minor allele frequency, sample size

maf <- 0.20
beta_null <- 0
beta_actual <- 0.3
sample_size <- 100
beta_estimate <- numeric(sample_size)
log_trait_prob <- numeric(sample_size)
trait_prob <- numeric(sample_size)
num_allele <- 2 # We can have at most 2 alleles at this SNP (0, 1, 2)
SE_OLS <- numeric(sample_size)
SE_BJK <- numeric(sample_size)
bjk_d <- 20
bjk_m <- 100
bjk_r <- sample_size - bjk_d
beta_ols <- numeric(sample_size)

set.seed(9)
for (i in 1:sample_size) { # 1000 trials
  snp_geno <- rbinom(sample_size, num_allele, maf)
  for (j in 1:sample_size) { # take a sample of 500 individuals
    log_trait_prob[j] <- beta_null + beta_actual * snp_geno[j] # get log-odds
    trait_prob[j] <- exp(log_trait_prob[j]) / (1 + exp(log_trait_prob[j])) #do exp
    
  }
  #make logit model to do logistic regression
  trait = rbinom(sample_size, 1, trait_prob) # binary model
  
  ols_fit <- lm(trait ~ snp_geno) # fit it for linear regression?
  beta_ols[i] <- coef(ols_fit)["snp_geno"]
  SE_OLS[i] <- summary(ols_fit)$coefficients["snp_geno", "Std. Error"]
  

  bjk_replicates <- numeric(bjk_m)
  for (l in 1:bjk_m) {
    bjk_remove_indices <- sample.int(sample_size, bjk_d)
    fit_m <- glm(trait[-bjk_remove_indices] ~ snp_geno[-bjk_remove_indices], family = binomial) #refit the data without the removed d indices
    beta_hat_m <- coef(fit_m)[2]
    bjk_replicates[l] <- beta_hat_m
  }
  b_bjk <- 0
  for (p in 1: bjk_m) {
    b_bjk <- b_bjk + bjk_replicates[p]
  }
  b_bjk <- b_bjk / bjk_m
  SE_bjk <- 0
  for (q in 1: bjk_m) {
    SE_bjk <- SE_bjk + (bjk_replicates[q] - b_bjk) ^ 2
  }
  SE_bjk <- (SE_bjk * bjk_r)/(bjk_d*(bjk_m - 1))
  SE_bjk <- sqrt(SE_bjk)
  SE_BJK[i] <- SE_bjk
  sim_model <- glm(trait ~ snp_geno, family = quasibinomial(link = "logit")) # logistic regression model using logit function
  beta_estimate[i] <- coef(sim_model)["snp_geno"] #gather beta-estimates of each trial
}
density_geno <- density(beta_estimate)
density_ols_SE <- density(SE_OLS)
density_bjk_SE <- density(SE_BJK)
plot(density_geno) # a unimodal normal distribution, centered around the true beta (0.3)
plot(density_ols_SE)
plot(density_bjk_SE)

