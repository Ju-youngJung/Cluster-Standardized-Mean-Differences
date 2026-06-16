#--------------------------------------------------------------------------------------
# Set environment
getwd()

Partial_d_clustered <- read.table("Partial_d_clustered_sum.txt")
head(Partial_d_clustered)
unique(Partial_d_clustered[,1:3])
names(Partial_d_clustered)

#--------------------------------------------------------------------------------------
# Accuracy of partial d

# Function to plot partial d plots
plot_boxplot_d_f <- function(beta_G, m, N, adj = 'none'){
  # subsetting data
  temp_dat <- Partial_d_clustered[round(Partial_d_clustered$beta_G,6) == round(beta_G, 6) &
                                    Partial_d_clustered$m == m &
                                    Partial_d_clustered$N == N, ]
  stopifnot(nrow(temp_dat) == 1e3)
  # plot based on adjustment (NULL, within, between, both)
  ylimit <- 3*sqrt(5)/sqrt(m)
  if(adj == 'none'){# Unconditional model
    boxplot.matrix(as.matrix(temp_dat[,c("dw1", "dw2")]), horizontal = T,
                   names = c(expression(d[W1]), expression(d[W2])),
                   main = expression(delta[W] ~ "Estimates (Unconditional Model)"), 
                   ylim = c(-ylimit,ylimit) + beta_G)
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("db1", "db2")]), horizontal = T,
                   names = c(expression(d[B1]), expression(d[B2])),
                   main = expression(delta[B] ~ "Estimates (Unconditional Model)"), 
                   ylim = c(-ylimit,ylimit) + beta_G)
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("dt1", "dt2")]), horizontal = T,
                   names = c(expression(d[T1]), expression(d[T2])),
                   main = expression(delta[T] ~ "Estimates (Unconditional Model)"), 
                   ylim = c(-ylimit,ylimit) + beta_G/sqrt(2))
    abline(v = beta_G/sqrt(2), lty = 2)
  }
  if(adj == 'within'){# Conditional model (adj for within)
    boxplot.matrix(as.matrix(temp_dat[,c("dw1_star", "dw2_star", "dw3_star")]), horizontal = T,
                   names = c(expression(d[W1]^"*"), expression(d[W2]^"*"), expression(d[W3]^"*")),
                   main = expression(delta[W]^"*" ~ "Estimates (Adj. for Within)"), 
                   ylim = c(-ylimit,ylimit) + beta_G)
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("db1_star", "db2_star", "db3_star")]), horizontal = T,
                   names = c(expression(d[B1]^"*"), expression(d[B2]^"*"), expression(d[B3]^"*")),
                   main = expression(delta[B]^"*" ~ "Estimates (Adj. for Within)"), 
                   ylim = c(-ylimit,ylimit) + beta_G)
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("dt1_star", "dt2_star", "dt3_star")]), horizontal = T,
                   names = c(expression(d[T1]^"*"), expression(d[T2]^"*"), expression(d[T3]^"*")),
                   main = expression(delta[T]^"*" ~ "Estimates (Adj. for Within)"), 
                   ylim = c(-ylimit,ylimit) + beta_G/sqrt(2))
    abline(v = beta_G/sqrt(2), lty = 2)
  }
  if(adj == 'between'){# Conditional model (adj for between)
    boxplot.matrix(as.matrix(temp_dat[,c("dw1_dagger", "dw2_dagger", "dw3_dagger")]), 
                   horizontal = T, ylim = c(-ylimit,ylimit) + beta_G, 
                   names = c(expression(d[W1]^"\u2020"), expression(d[W2]^"\u2020"), expression(d[W3]^"\u2020")),
                   main = expression(delta[W]^"\u2020" ~ "Estimates (Adj. for Between)"))
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("db1_dagger", "db2_dagger", "db3_dagger")]), 
                   horizontal = T, ylim = c(-ylimit,ylimit) + beta_G,
                   names = c(expression(d[B1]^"\u2020"), expression(d[B2]^"\u2020"), expression(d[B3]^"\u2020")),
                   main = expression(delta[B]^"\u2020" ~ "Estimates (Adj. for Between)"))
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("dt1_dagger", "dt2_dagger", "dt3_dagger")]), 
                   horizontal = T, ylim = c(-ylimit,ylimit) + beta_G/sqrt(2),
                   names = c(expression(d[T1]^"\u2020"), expression(d[T2]^"\u2020"), expression(d[T3]^"\u2020")),
                   main = expression(delta[T]^"\u2020" ~ "Estimates (Adj. for Between)"))
    abline(v = beta_G/sqrt(2), lty = 2)
  }
  if(adj == 'both'){# Conditional model (adj for both)
    boxplot.matrix(as.matrix(temp_dat[,c("dw1_ddagger", "dw2_ddagger", "dw3_ddagger")]), 
                   horizontal = T, ylim = c(-ylimit,ylimit) + beta_G,
                   names = c(expression(d[W1]^"\u2021"), expression(d[W2]^"\u2021"), expression(d[W3]^"\u2021")),
                   main = expression(delta[W]^"\u2021" ~ "Estimates (Adj. for Both)"))
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("db1_ddagger", "db2_ddagger", "db3_ddagger")]), 
                   horizontal = T, ylim = c(-ylimit,ylimit) + beta_G,
                   names = c(expression(d[B1]^"\u2021"), expression(d[B2]^"\u2021"), expression(d[B3]^"\u2021")),
                   main = expression(delta[B]^"\u2021" ~ "Estimates (Adj. for Both)"))
    abline(v = beta_G, lty = 2)
    boxplot.matrix(as.matrix(temp_dat[,c("dt1_ddagger", "dt2_ddagger", "dt3_ddagger")]), 
                   horizontal = T, ylim = c(-ylimit,ylimit) + beta_G/sqrt(2),
                   names = c(expression(d[T1]^"\u2021"), expression(d[T2]^"\u2021"), expression(d[T3]^"\u2021")),
                   main = expression(delta[T]^"\u2021" ~ "Estimates (Adj. for Both)"))
    abline(v = beta_G/sqrt(2), lty = 2)
  }
}

# 1_ Unconditional model
# png('1_boxplot_d_uncond.png', width = 3200, height = 2000, res = 300)
# par(mfrow = c(2,2), mar = c(2,4,4,2))
# plot_boxplot_d_f(beta_G = 0, m = 5, N = 200)
# dev.off()
# 
# # Conditional model (adj for within)
# png('2_boxplot_d_cond_within.png', width = 3200, height = 2000, res = 300)
# par(mfrow = c(2,2), mar = c(2,4,4,2))
# plot_boxplot_d_f(beta_G = 0, m = 5, N = 200, adj = 'within')
# dev.off()
# 
# # Conditional model (adj for between)
# png('3_boxplot_d_cond_between.png', width = 3200, height = 2000, res = 300)
# par(mfrow = c(2,2), mar = c(2,4,4,2))
# plot_boxplot_d_f(beta_G = 0, m = 5, N = 200, adj = 'between')
# dev.off()
# 
# # Conditional model (adj for both)
# png('4_boxplot_d_cond_both.png', width = 3200, height = 2000, res = 300)
# par(mfrow = c(2,2), mar = c(2,4,4,2))
# plot_boxplot_d_f(beta_G = 0, m = 5, N = 200, adj = 'both')
# dev.off()

#-------------------------
# 1_ beta = 0, m = 5, N = 200
png('1_boxplot_d_deltat0_m5_N200.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0, m = 5, N = 200)
plot_boxplot_d_f(beta_G = 0, m = 5, N = 200, adj = 'within')
plot_boxplot_d_f(beta_G = 0, m = 5, N = 200, adj = 'between')
plot_boxplot_d_f(beta_G = 0, m = 5, N = 200, adj = 'both')
dev.off()

#-------------------------
# 2_ beta = 0, m = 5, N = 800
png('2_boxplot_d_deltat0_m5_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0, m = 5, N = 800)
plot_boxplot_d_f(beta_G = 0, m = 5, N = 800, adj = 'within')
plot_boxplot_d_f(beta_G = 0, m = 5, N = 800, adj = 'between')
plot_boxplot_d_f(beta_G = 0, m = 5, N = 800, adj = 'both')
dev.off()

#-------------------------
# 3_ beta = 0, m = 40, N = 800
png('3_boxplot_d_deltat0_m40_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0, m = 40, N = 800)
plot_boxplot_d_f(beta_G = 0, m = 40, N = 800, adj = 'within')
plot_boxplot_d_f(beta_G = 0, m = 40, N = 800, adj = 'between')
plot_boxplot_d_f(beta_G = 0, m = 40, N = 800, adj = 'both')
dev.off()

#-------------------------
# 4_ beta = 0.5*sqrt(2), m = 5, N = 200
png('4_boxplot_d_deltat0.5_m5_N200.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 200)
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 200, adj = 'within')
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 200, adj = 'between')
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 200, adj = 'both')
dev.off()

#-------------------------
# 5_ beta = 0.5*sqrt(2), m = 5, N = 800
png('5_boxplot_d_deltat0.5_m5_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 800)
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 800, adj = 'within')
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 800, adj = 'between')
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 5, N = 800, adj = 'both')
dev.off()

#-------------------------
# 6_ beta = 0.5*sqrt(2), m = 40, N = 800
png('6_boxplot_d_deltat0.5_m40_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 40, N = 800)
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 40, N = 800, adj = 'within')
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 40, N = 800, adj = 'between')
plot_boxplot_d_f(beta_G = 0.5*sqrt(2), m = 40, N = 800, adj = 'both')
dev.off()

#-------------------------
# 7_ beta = 0.75*sqrt(2), m = 5, N = 200
png('7_boxplot_d_deltat0.75_m5_N200.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 200)
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 200, adj = 'within')
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 200, adj = 'between')
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 200, adj = 'both')
dev.off()

#-------------------------
# 8_ beta = 0.75*sqrt(2), m = 5, N = 800
png('8_boxplot_d_deltat0.75_m5_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 800)
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 800, adj = 'within')
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 800, adj = 'between')
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 5, N = 800, adj = 'both')
dev.off()

#-------------------------
# 9_ beta = 0.75*sqrt(2), m = 40, N = 800
png('9_boxplot_d_deltat0.75_m40_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 40, N = 800)
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 40, N = 800, adj = 'within')
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 40, N = 800, adj = 'between')
plot_boxplot_d_f(beta_G = 0.75*sqrt(2), m = 40, N = 800, adj = 'both')
dev.off()

#--------------------------------------------------------------------------------------
# Accuracy of v_d

# Function to plot vd for partial d plots
plot_boxplot_vd_f <- function(beta_G, m, N, adj = 'none'){
  # subsetting data
  temp_dat <- Partial_d_clustered[round(Partial_d_clustered$beta_G,6) == round(beta_G, 6) &
                                    Partial_d_clustered$m == m &
                                    Partial_d_clustered$N == N, ]
  # plot based on adjustment (NULL, within, between, both)
  ylimit <- 5/m
  if(adj == 'none'){# Unconditional model
    boxplot.matrix(as.matrix(temp_dat[,c("v_dw0", "v_dw1", "v_dw2")]), horizontal = T,
                   names = c(expression(Var(d[W0])), expression(Var(d[W1])), expression(Var(d[W2]))),
                   main = expression(Var(d[W]) ~ "Estimates (Unconditional Model)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dw1), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dw2), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_db0", "v_db1", "v_db2")]), horizontal = T,
                   names = c(expression(Var(d[B0])), expression(Var(d[B1])), expression(Var(d[B2]))),
                   main = expression(Var(d[B]) ~ "Estimates (Unconditional Model)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$db1), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$db2), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_dt0", "v_dt1", "v_dt2")]), horizontal = T,
                   names = c(expression(Var(d[T0])), expression(Var(d[T1])), expression(Var(d[T2]))),
                   main = expression(Var(d[T]) ~ "Estimates (Unconditional Model)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dt1), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dt2), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
  }
  if(adj == 'within'){# Conditional model (adj for within)
    boxplot.matrix(as.matrix(temp_dat[,c("v_dw0_star", "v_dw1_star", "v_dw2_star")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[W0]^"*")), expression(Var(d[W1]^"*")), expression(Var(d[W2]^"*"))),
                   main = expression(Var(d[W]^"*") ~ "Estimates (Adj. for Within)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dw1_star), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dw2_star), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_db0_star", "v_db1_star", "v_db2_star")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[B0]^"*")), expression(Var(d[B1]^"*")), expression(Var(d[B2]^"*"))),
                   main = expression(Var(d[B]^"*") ~ "Estimates (Adj. for Within)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$db1_star), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$db2_star), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_dt0_star", "v_dt1_star", "v_dt2_star")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[T0]^"*")), expression(Var(d[T1]^"*")), expression(Var(d[T2]^"*"))),
                   main = expression(Var(d[T]^"*") ~ "Estimates (Adj. for Within)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dt1_star), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dt2_star), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
  }
  if(adj == 'between'){# Conditional model (adj for between)
    boxplot.matrix(as.matrix(temp_dat[,c("v_dw0_dagger", "v_dw1_dagger", "v_dw2_dagger")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[W0]^"\u2020")), expression(Var(d[W1]^"\u2020")), expression(Var(d[W2]^"\u2020"))),
                   main = expression(Var(d[W]^"\u2020") ~ "Estimates (Adj. for Between)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dw1_dagger), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dw2_dagger), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_db0_dagger", "v_db1_dagger", "v_db2_dagger")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[B0]^"\u2020")), expression(Var(d[B1]^"\u2020")), expression(Var(d[B2]^"\u2020"))),
                   main = expression(Var(d[B]^"\u2020") ~ "Estimates (Adj. for Between)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$db1_dagger), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$db2_dagger), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_dt0_dagger", "v_dt1_dagger", "v_dt2_dagger")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[T0]^"\u2020")), expression(Var(d[T1]^"\u2020")), expression(Var(d[T2]^"\u2020"))),
                   main = expression(Var(d[T]^"\u2020") ~ "Estimates (Adj. for Between)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dt1_dagger), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dt2_dagger), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
  }
  if(adj == 'both'){# Conditional model (adj for both)
    boxplot.matrix(as.matrix(temp_dat[,c("v_dw0_ddagger", "v_dw1_ddagger", "v_dw2_ddagger")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[W0]^"\u2021")), expression(Var(d[W1]^"\u2021")), expression(Var(d[W2]^"\u2021"))),
                   main = expression(Var(d[W]^"\u2021") ~ "Estimates (Adj. for Both)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dw1_ddagger), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dw2_ddagger), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_db0_ddagger", "v_db1_ddagger", "v_db2_ddagger")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[B0]^"\u2021")), expression(Var(d[B1]^"\u2021")), expression(Var(d[B2]^"\u2021"))),
                   main = expression(Var(d[B]^"\u2021") ~ "Estimates (Adj. for Both)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$db1_ddagger), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$db2_ddagger), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
    
    boxplot.matrix(as.matrix(temp_dat[,c("v_dt0_ddagger", "v_dt1_ddagger", "v_dt2_ddagger")]), 
                   horizontal = T, 
                   names = c(expression(Var(d[T0]^"\u2021")), expression(Var(d[T1]^"\u2021")), expression(Var(d[T2]^"\u2021"))),
                   main = expression(Var(d[T]^"\u2021") ~ "Estimates (Adj. for Both)"), ylim = c(0,ylimit))
    lines(x = rep(var(temp_dat$dt1_ddagger), 100), y = seq(1.5, 2.5, length.out = 100), lty = 2)
    lines(x = rep(var(temp_dat$dt2_ddagger), 100), y = seq(2.5, 3.5, length.out = 100), lty = 2)
  }
}

#-------------------------
# 1_ beta = 0, m = 5, N = 200
png('1_boxplot_vd_deltat0_m5_N200.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 200)
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 200, adj = 'within')
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 200, adj = 'between')
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 200, adj = 'both')
dev.off()

#-------------------------
# 2_ beta = 0, m = 5, N = 800
png('2_boxplot_vd_deltat0_m5_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 800)
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 800, adj = 'within')
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 800, adj = 'between')
plot_boxplot_vd_f(beta_G = 0, m = 5, N = 800, adj = 'both')
dev.off()

#-------------------------
# 3_ beta = 0, m = 40, N = 800
png('3_boxplot_vd_deltat0_m40_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0, m = 40, N = 800)
plot_boxplot_vd_f(beta_G = 0, m = 40, N = 800, adj = 'within')
plot_boxplot_vd_f(beta_G = 0, m = 40, N = 800, adj = 'between')
plot_boxplot_vd_f(beta_G = 0, m = 40, N = 800, adj = 'both')
dev.off()

#-------------------------
# 4_ beta = 0.5*sqrt(2), m = 5, N = 200
png('4_boxplot_vd_deltat0.5_m5_N200.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 200)
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 200, adj = 'within')
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 200, adj = 'between')
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 200, adj = 'both')
dev.off()

#-------------------------
# 5_ beta = 0.5*sqrt(2), m = 5, N = 800
png('5_boxplot_vd_deltat0.5_m5_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 800)
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 800, adj = 'within')
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 800, adj = 'between')
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 5, N = 800, adj = 'both')
dev.off()

#-------------------------
# 6_ beta = 0.5*sqrt(2), m = 40, N = 800
png('6_boxplot_vd_deltat0.5_m40_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 40, N = 800)
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 40, N = 800, adj = 'within')
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 40, N = 800, adj = 'between')
plot_boxplot_vd_f(beta_G = 0.5*sqrt(2), m = 40, N = 800, adj = 'both')
dev.off()

#-------------------------
# 7_ beta = 0.75*sqrt(2), m = 5, N = 200
png('7_boxplot_vd_deltat0.75_m5_N200.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 200)
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 200, adj = 'within')
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 200, adj = 'between')
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 200, adj = 'both')
dev.off()

#-------------------------
# 8_ beta = 0.75*sqrt(2), m = 5, N = 800
png('8_boxplot_vd_deltat0.75_m5_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 800)
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 800, adj = 'within')
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 800, adj = 'between')
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 5, N = 800, adj = 'both')
dev.off()

#-------------------------
# 9_ beta = 0.75*sqrt(2), m = 40, N = 800
png('9_boxplot_vd_deltat0.75_m40_N800.png', width = 3000, height = 3600, res = 300)
par(mfrow = c(4,3), mar = c(2,4,4,2))
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 40, N = 800)
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 40, N = 800, adj = 'within')
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 40, N = 800, adj = 'between')
plot_boxplot_vd_f(beta_G = 0.75*sqrt(2), m = 40, N = 800, adj = 'both')
dev.off()