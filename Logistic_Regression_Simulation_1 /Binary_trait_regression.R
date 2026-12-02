#Binary trait, minor allele frequency, sample size

maf <- 0.20
beta_null <- 0
beta_actual <- 0.3
sample_size <- 500
beta_estimate <- numeric(sample_size)
log_trait_prob <- numeric(sample_size)
trait_prob <- numeric(sample_size)
num_allele <- 2 # We can have at most 2 alleles at this SNP (0, 1, 2)

for (i in 1:1000) { # 1000 trials
  set.seed(3)
  snp_geno <- rbinom(sample_size, num_allele, maf)
  for (j in 1:500) { # take a sample of 500 individuals
    log_trait_prob[j] = beta_null + beta_actual * snp_geno[j] # get log-odds
    trait_prob[j] = exp(log_trait_prob[j]) / (1 + exp(log_trait_prob[j])) #do exp
  }
  #make logit model to do logistic regression
  trait = rbinom(sample_size, 1, trait_prob)
  sim_model <- glm(trait ~ snp_geno, family = quasibinomial(link = "logit")) 
  summary(sim_model)
  beta_estimate[i] <- coef(sim_model)["snp_geno"] #gather beta-estimates of each trial
}
density_geno <- density(beta_estimate)
plot(density_geno) # a unimodal normal distribution, centered around the true beta (0.3)

