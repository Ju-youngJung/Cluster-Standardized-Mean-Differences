#--------------------------------------------------------------------------------------
# Set environment
library(Matrix)
library(MASS)
library(lme4)
library(VCA)
library(merDeriv)

# function to simulate partial d from cluster design
cluster_design_sim <- function(m, N, beta_G, sigma2_xw, sigma2_xb, S = 1000){
    
    # function to compute partial d estimates and variances
    partial_d_var_f <- function(model_uncond = NULL, model_cond = NULL, 
                                var_var_cond = NULL, adj = "none"){
        # Obtain sigma2_hat_w and sigma2_hat_b from unconditional model
        sigma2_hat_w <- summary(model_uncond)$sigma^2
        sigma2_hat_b <- as.numeric(summary(model_uncond)$varcor)
        
        # Calculation for unconditional model
        if(!is.null(model_uncond) & is.null(model_cond) & adj == "none"){
            beta_hat <- summary(model_uncond)$coefficients[2,1]
            var_beta_hat <- (summary(model_uncond)$coefficients[2,2])^2
            var_var <- vcov(model_uncond, full = TRUE)[3:4,3:4]
            # dw
            dw1 <- beta_hat/sqrt(S2_w)
            # print(c(S2_w, N, m))
            dw2 <- beta_hat/sqrt(sigma2_hat_w)
            v_dw0 <- var_beta_hat/sigma2_hat_w
            v_dw1 <- var_beta_hat/sigma2_hat_w + dw1^2/2/(N - 2*m)
            v_dw2 <- var_beta_hat/sigma2_hat_w + dw2^2*as.numeric(var_var[2,2])/4/sigma2_hat_w^2
            # db
            db1 <- beta_hat/sqrt(S2_w)*sqrt(1)
            db2 <- beta_hat/sqrt(sigma2_hat_b)
            v_db0 <- var_beta_hat/sigma2_hat_b
            v_db1 <- var_beta_hat/sigma2_hat_b + db1^2/2/(N - 2*m)
            v_db2 <- var_beta_hat/sigma2_hat_b + db2^2*as.numeric(var_var[1,1])/4/sigma2_hat_b^2
            # dt
            dt1 <- beta_hat/sqrt(S2_w)*sqrt(0.5)
            dt2 <- beta_hat/sqrt(sigma2_hat_w + sigma2_hat_b)
            v_dt0 <- var_beta_hat/(sigma2_hat_w + sigma2_hat_b)
            v_dt1 <- var_beta_hat/(sigma2_hat_w + sigma2_hat_b) + dt1^2/2/(N - 2*m)
            v_dt2 <- var_beta_hat/(sigma2_hat_w + sigma2_hat_b) + 
                dt2^2*sum(var_var)/4/(sigma2_hat_w + sigma2_hat_b)^2
            
            # output
            return(
                data.frame(dw1, dw2 = dw2, v_dw0 = v_dw0, v_dw1 = v_dw1, v_dw2 = v_dw2,
                           db1, db2 = db2, v_db0 = v_db0, v_db1 = v_db1, v_db2 = v_db2,
                           dt1, dt2 = dt2, v_dt0 = v_dt0, v_dt1 = v_dt1, v_dt2 = v_dt2)
            )
        }
        # Calculation for conditional models
        if(!is.null(model_uncond) & !is.null(model_cond)){
            beta_hat_cond <- summary(model_cond)$coefficients[2,1]
            var_beta_hat_cond <- (summary(model_cond)$coefficients[2,2])^2
            sigma2_hat_w_cond <- summary(model_cond)$sigma^2
            sigma2_hat_b_cond <- as.numeric(summary(model_cond)$varcor)
            # dw_cond
            dw1_cond <- beta_hat_cond/sqrt(S2_w)
            dw2_cond <- beta_hat_cond/sqrt(sigma2_hat_w)
            dw3_cond <- beta_hat_cond/sqrt(sigma2_hat_w_cond)
            v_dw0_cond <- var_beta_hat_cond/sigma2_hat_w
            v_dw1_cond <- var_beta_hat_cond/sigma2_hat_w + dw1_cond^2/2/(N - 2*m)
            v_dw2_cond <- var_beta_hat_cond/sigma2_hat_w + 
                dw2_cond^2*as.numeric(var_var_cond[2,2])/4/sigma2_hat_w_cond^2
            # db_cond
            db1_cond <- beta_hat_cond/sqrt(S2_w)*sqrt(1)
            db2_cond <- beta_hat_cond/sqrt(sigma2_hat_b)
            db3_cond <- beta_hat_cond/sqrt(sigma2_hat_b_cond)
            v_db0_cond <- var_beta_hat_cond/sigma2_hat_w
            v_db1_cond <- var_beta_hat_cond/sigma2_hat_w + db1_cond^2/2/(N - 2*m)
            v_db2_cond <- var_beta_hat_cond/sigma2_hat_w + 
                db2_cond^2*as.numeric(var_var_cond[1,1])/4/sigma2_hat_w_cond^2
            # dt_cond
            dt1_cond <- beta_hat_cond/sqrt(S2_w)*sqrt(0.5)
            dt2_cond <- beta_hat_cond/sqrt(sigma2_hat_w + sigma2_hat_b)
            dt3_cond <- beta_hat_cond/sqrt(sigma2_hat_w_cond + sigma2_hat_b_cond)
            v_dt0_cond <- var_beta_hat_cond/(sigma2_hat_w + sigma2_hat_b)
            v_dt1_cond <- var_beta_hat_cond/(sigma2_hat_w + sigma2_hat_b) + 
                dt1_cond^2/2/(N - 2*m)
            v_dt2_cond <- var_beta_hat_cond/(sigma2_hat_w + sigma2_hat_b) + 
                dt2_cond^2*
                sum(diag(c(sigma2_hat_w/sigma2_hat_w_cond, 
                           sigma2_hat_b/sigma2_hat_b_cond))%*%var_var_cond%*%
                        diag(c(sigma2_hat_w/sigma2_hat_w_cond, 
                               sigma2_hat_b/sigma2_hat_b_cond)))/
                4/(sigma2_hat_w + sigma2_hat_b)^2
            # print(c(sigma2_hat_w, sigma2_hat_w_cond, sigma2_hat_b, sigma2_hat_b_cond))
            # print(diag(c(sigma2_hat_w/sigma2_hat_w_cond, 
            #              sigma2_hat_b/sigma2_hat_b_cond))%*%var_var_cond%*%
            #           diag(c(sigma2_hat_w/sigma2_hat_w_cond, 
            #                  sigma2_hat_b/sigma2_hat_b_cond)))
            
            # output for
            # 1. covariate adjusted for within-variability
            if(adj == "within"){
                return(
                    data.frame(dw1_star = dw1_cond, dw2_star = dw2_cond, dw3_star = dw3_cond, 
                               v_dw0_star = v_dw0_cond, v_dw1_star = v_dw1_cond, 
                               v_dw2_star = v_dw2_cond,
                               db1_star = db1_cond, db2_star = db2_cond, db3_star = db3_cond, 
                               v_db0_star = v_db0_cond, v_db1_star = v_db1_cond, 
                               v_db2_star = v_db2_cond,
                               dt1_star = dt1_cond, dt2_star = dt2_cond, dt3_star = dt3_cond, 
                               v_dt0_star = v_dt0_cond, v_dt1_star = v_dt1_cond, 
                               v_dt2_star = v_dt2_cond)
                )
            }
            # 2. covariate adjusted for between-variability
            if(adj == "between"){
                return(
                    data.frame(dw1_dagger = dw1_cond, dw2_dagger = dw2_cond, 
                               dw3_dagger = dw3_cond, v_dw0_dagger = v_dw0_cond, 
                               v_dw1_dagger = v_dw1_cond, v_dw2_dagger = v_dw2_cond,
                               db1_dagger = db1_cond, db2_dagger = db2_cond, 
                               db3_dagger = db3_cond, v_db0_dagger = v_db0_cond, 
                               v_db1_dagger = v_db1_cond, v_db2_dagger = v_db2_cond,
                               dt1_dagger = dt1_cond, dt2_dagger = dt2_cond, 
                               dt3_dagger = dt3_cond, v_dt0_dagger = v_dt0_cond, 
                               v_dt1_dagger = v_dt1_cond, v_dt2_dagger = v_dt2_cond)
                )
            }
            # 3. covariate adjusted for both variabilities
            if(adj == "both"){
                return(
                    data.frame(dw1_ddagger = dw1_cond, dw2_ddagger = dw2_cond, 
                               dw3_ddagger = dw3_cond, v_dw0_ddagger = v_dw0_cond, 
                               v_dw1_ddagger = v_dw1_cond, v_dw2_ddagger = v_dw2_cond,
                               db1_ddagger = db1_cond, db2_ddagger = db2_cond, 
                               db3_ddagger = db3_cond, v_db0_ddagger = v_db0_cond, 
                               v_db1_ddagger = v_db1_cond, v_db2_ddagger = v_db2_cond,
                               dt1_ddagger = dt1_cond, dt2_ddagger = dt2_cond, 
                               dt3_ddagger = dt3_cond, v_dt0_ddagger = v_dt0_cond, 
                               v_dt1_ddagger = v_dt1_cond, v_dt2_ddagger = v_dt2_cond)
                )
            }
        }
    }
    
    # List of S datasets
    dat_list <- data.frame(trt = rep(rep(0:1, each = 2*m), S), 
                           group = rep(rep(rep(1:m, each = 2), 2), S))
    dat_list <- split(dat_list, rep(1:S, each = 4*m))
    dat_list <- lapply(dat_list, function(dat)
        rbind(dat, 
              data.frame(trt = sample(0:1, N - 4*m, replace = T), 
                         group = sample(1:m, N - 4*m, replace = T))))
    dat_list <- lapply(dat_list, function(dat)
        data.frame(trt = dat$trt,
                   group = as.factor((dat$trt == 1)*(dat$group + m) +
                                         (dat$trt != 1)*dat$group)))
    # covariate adjust for within
    dat_list <- lapply(dat_list, function(dat)
        cbind(dat, 
              data.frame(xw = rnorm(N, sd = sqrt(sigma2_xw)))) )
    # covariate adjust for between
    dat_list <- lapply(dat_list, function(dat)
        cbind(dat, 
              data.frame(xb = rnorm(2*m, sd = sqrt(sigma2_xb))[dat$group])) )
    # Outcome variable
    dat_list <- lapply(dat_list, function(dat){
        # covariance matrix
        Sigma <- outer(dat$group, dat$group, function(x,y)x==y)*(1-sigma2_xb) + 
            diag(1 - sigma2_xw, N)
        cbind(dat, 
              data.frame(y = mvrnorm(1, dat$trt*beta_G + dat$xw + dat$xb, Sigma)))
    })
    # partial d's and correpsonding v_d's
    out_list <- lapply(dat_list, function(dat){
        # fit unconditional model
        model_uncond <- lmer(y ~ trt + (1|group), data = dat)
        S2_w <- sum(residuals(lm(y ~ group - 1, data = dat))^2)/(N - 2*m)
        # print(S2_w)
        # fit conditional models
        model_cond_with <- lmer(y ~ trt + xw + (1|group), data = dat)
        fit <- anovaMM(y ~ trt + xw + (group), Data = dat)
        inf <- VCAinference(fit, VarVC=TRUE, quiet = T)
        var_var_star <- matrix(inf$VCAobj$VarCov, 2, 2)
        # print(var_var_star)
        model_cond_btw <- lmer(y ~ trt + xb + (1|group), data = dat)
        fit <- anovaMM(y ~ trt + xb + (group), Data = dat)
        inf <- VCAinference(fit, VarVC=TRUE, quiet = T)
        var_var_dagger <- matrix(inf$VCAobj$VarCov, 2, 2)
        # print(var_var_dagger)
        model_cond_both <- lmer(y ~ trt + xw + xb + (1|group), data = dat)
        fit <- anovaMM(y ~ trt + xw + xb + (group), Data = dat)
        inf <- VCAinference(fit, VarVC=TRUE, quiet = T)
        var_var_ddagger <- matrix(inf$VCAobj$VarCov, 2, 2)
        # print(var_var_ddagger)
        
        environment(partial_d_var_f) <- environment()
        cbind(# Unconditional model
            partial_d_var_f(model_uncond = model_uncond),
            # Conditional model adjusted for within
            partial_d_var_f(model_uncond = model_uncond, model_cond = model_cond_with,
                            var_var_cond = var_var_star, adj = 'within'),
            # Conditional model adjusted for between
            partial_d_var_f(model_uncond = model_uncond, model_cond = model_cond_btw,
                            var_var_cond = var_var_dagger, adj = 'between'),
            # Conditional model adjusted for both
            partial_d_var_f(model_uncond = model_uncond, model_cond = model_cond_both,
                            var_var_cond = var_var_ddagger, adj = 'both'))
    })
    
    do.call('rbind', out_list)
}

# cluster_design_out <- cluster_design_sim(m = 10, N = 100, beta_G = 1, sigma2_xw = 0.5, 
#                                          sigma2_xb = 0.5)
# write.table(cluster_design_out, "cluster_design_out_m10_N100.txt")

#------------------------------------------------------
# Packages
#------------------------------------------------------
library(Matrix)
library(MASS)
library(lme4)
library(VCA)
library(merDeriv)
library(rlecuyer)
library(foreach)
library(doSNOW)
library(doParallel)

#------------------------------------------------------
# Parameters and other info needed
#------------------------------------------------------
registerDoSNOW(makeCluster(6))

delta_T_v <- c(0, 0.25, 0.5, 0.75, 1)
m_v <- c(5, 10, 20, 40)
N_v <- c(200, 400, 600, 800)

set.seed(77777)
nrep <- 500
cond <- expand.grid(beta_G = delta_T_v*sqrt(2), m = m_v, N = N_v)
pb <- txtProgressBar(0, nrep, style = 3)
progress <- function(x) setTxtProgressBar(pb, x)
opts <- list(progress = progress)
#------------------------------------------------------

#-------------------------------------------------------
# Partial d for clustered design simulation
#-------------------------------------------------------

Partial_d_clustered_sum <- foreach(i = 1:nrow(cond)) %:%
    foreach(j = seq_len(nrep),
            .packages = c("Matrix", "MASS", "lme4", "VCA", "merDeriv"),
            .combine = "rbind",
            .errorhandling = 'remove',
            progress) %dopar% {
                cbind(cond[i, ],
                      cluster_design_sim(m = cond[i, "m"], N = cond[i, "N"], 
                                         beta_G = cond[i, "beta_G"], sigma2_xw = 0.5, 
                                         sigma2_xb = 0.5, S = 2))
                # cond[i, ]
            } # end foreach
#------------------------------------------------------
# str(Partial_d_clustered_sum)
Partial_d_clustered_sum <- do.call(rbind.data.frame, Partial_d_clustered_sum)
str(Partial_d_clustered_sum)
head(Partial_d_clustered_sum)
tail(Partial_d_clustered_sum)

write.table(Partial_d_clustered_sum, "Partial_d_clustered_sum.txt")