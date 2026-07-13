library(tidyverse)

## Huisman Multi-species

gen_Huisman <- function(n, tau = 10,include_resources=FALSE,N0=NULL,R0=NULL)
{
  require(deSolve)
  # initial values & coefficients (Huisman & Weissing 2001, Fig. 2)
  if(is.null(N0)){
    # N0 <- c(N1=0.1, N2=0.1, N3=0.1, N4=0.1, N5=0.1)
    N0 <- c(N1=7.9, N2=6.5, N3=6.5, N4=6.5, N5=6.5)
  }
  if(is.null(R0)){
    # R0 <- c(R1=10, R2=10, R3=10)
    R0 <- c(R1=5.8, R2=5.3, R3=5.3)
  }
  
  num_N <- length(N0)
  num_R <- length(R0)
  
  ps <- list()
  ps$S <- c(10, 10, 10)
  
  # Figure 1
  ps$K <- matrix(c(0.20, 0.05, 0.50, 0.05, 0.50,
                   0.15, 0.06, 0.05, 0.50, 0.30,
                   0.15, 0.50, 0.30, 0.06, 0.05), nrow = num_R, byrow = TRUE)
  ps$C <- matrix(c(0.20, 0.10, 0.10, 0.10, 0.10,
                   0.10, 0.20, 0.10, 0.10, 0.20,
                   0.10, 0.10, 0.20, 0.20, 0.10), nrow = num_R, byrow = TRUE)
  ## Figure 2 & 3
  #   ps$K <- matrix(c(0.20, 0.05, 1.00, 0.05, 1.20, 
  #                 0.25, 0.10, 0.05, 1.00, 0.40, 
  #                 0.15, 0.95, 0.35, 0.10, 0.05), nrow = num_R, byrow = TRUE)
  #   ps$C <- matrix(c(0.20, 0.10, 0.10, 0.10, 0.10, 
  #                 0.10, 0.20, 0.10, 0.10, 0.20, 
  #                 0.10, 0.10, 0.20, 0.20, 0.10), nrow = num_R, byrow = TRUE)# step function
  ps$r <- rep.int(1, num_N) # maximum growth rate
  ps$m <- rep.int(0.25, num_N) # mortality
  ps$D <- 0.25
  
  
  
  dF <- function(t,x,ps)
  {
    N <- x[1:num_N]
    R <- x[num_N+(1:num_R)]
    mu <- ps$r * apply(R / (ps$K + R), 2, min)
    
    return(list(c(N * (mu - ps$m) ,
                  ps$D * (ps$S - R) - colSums(t(ps$C) * mu * N))))
  }
  
  timepoints <- seq(1,n)*tau
  # model_data <- lsoda(c(N0,R0),timepoints,dF,parms =  ps,hmax = 0.01,maxsteps = 5000)
  model_data <- lsode(c(N0,R0),timepoints,dF,parms =  ps)
  # model_data <- ode(c(N0,R0),timepoints,dF,parms =  ps,hini = 0.01,"rk4")
  model_data <- as.data.frame(model_data)
  
  # return(list(N = N, R = R))
  if(include_resources){
    return(model_data) 
  }else{
    return(model_data[,1:(num_N+1)])
  }
}



## Repressilator network

require('deSolve')

gen_1and2_Repress <- function(n=1000,mu){
  
  # transcribed from equations 1, 2, and 3 in Volkov and Zhurov 2014
  yinit <- c(a=1.5,b=12,c=2.5,A=1.1,B=10,C=2.6,S=0.08,
           a=2.0,b=7.,c=2.9,A=1.8,B=8.8,C=2.6,S=0.03,
           a=2.0,b=7.,c=2.9,A=1.8,B=8.8,C=2.6,S=0.03)
  
  
  use_col <- c(1,1+c((1:3),(1:3)+7,(1:3)+14))
  
  mu_D <- list(alpha = 35,
               beta = 2,
               kappa = 45,
               ks0 = 1.0,
               ks1 = 0.025,
               h = 2.6,
               eta = 2.0)
  
  mu_R1 <- list(alpha = 25,
                beta = 1.,
                kappa = 40,
                gamma = 0.3,
                ks0 = 1.0,
                ks1 = 0.025,
                h = 2.6,
                eta = 2.0)
  
  # mu_R2 <- list(alpha = 32,
  #               beta = 2,
  #               kappa = 40,
  #               gamma = 0.2,
  #               ks0 = 3.0, # degradation rate of S
  #               ks1 = 0.027, # synthesis rate of S proportionality to B
  #               h = 2.65, # rate of diffusion of S to environment
  #               eta = 0)
  
## Parameters from Sp2024.
  
  mu_R2 <- list(alpha = 32,
                beta = 2,
                kappa = 40,
                gamma = 0.15,
                ks0 = 3.0, # degradation rate of S
                ks1 = 0.032, # synthesis rate of S proportionality to B
                h = 2.65, # rate of diffusion of S to environment
                eta = 4.0)
  
  short_name <- function(x){
    names(x) <- gsub(".*_", "", names(x))
    return(x)
  }
  
  F_Rep <- function(t,x,mu){ 
    force(mu)
    with(as.list(c(x, mu)),{
      return( c(
        a = -a + alpha/(1 + C^h),
        b = -b + alpha/(1 + A^h),
        c = -c + alpha/(1 + B^h) + kappa*S/(1 + S),
        A = beta*(a - A),
        B = beta*(b - B),
        C = beta*(c - C),
        S = -ks0*S + ks1*B - eta*S
      )) } )}
  
  F_Rep_res <- function(t,x,mu){ 
    force(mu)
    with(as.list(c(x, mu)),{
      return( c(
        a = -a + alpha/(1 + C^h),
        b = -b + alpha/(1 + A^h + gamma*A2^h),
        c = -c + alpha/(1 + B^h) + kappa*S/(1 + S),
        A = beta*(a - A),
        B = beta*(b - B),
        C = beta*(c - C),
        S = -ks0*S + ks1*B - eta*S
      )) } )}
  
  big_F <- function(t,y,mu){
    x1 <- c(short_name(y)[c(1,2,3,4,5,6,7)]) # A_D
    x2 <- c(short_name(y)[c(8,9,10,11,12,13,14)],A2=unname(y[4])) # include A_D 
    # x3 <- c(short_name(y)[15:21],A2=unname(y[5])) # include B_D
    x3 <- c(short_name(y)[15:21],A2=unname(y[6])) # include C_D
    list( c( F_Rep(t,x1,mu[[1]]),
             F_Rep_res(t,x2,mu[[2]]),
             F_Rep_res(t,x3,mu[[3]])
    ))
  }
  
  #### ODE SOLVE
  tau <- 1.5
  ts <- seq(1,n)*tau
  

  
  model_data <- ode(yinit, ts, big_F,parms=list(mu_D,mu_R1,mu_R2))
  
  Adj_big_F <- numDeriv::jacobian(function(y) big_F(0,y,list(mu_D,mu_R1,mu_R2))[[1]],yinit)
  Adj_big_F <- 1.0*(abs(Adj_big_F %*% Adj_big_F) > 0.000001)
  
  
  
  Adj_1 <- Adj_big_F[use_col[-1]-1,use_col[-1]-1] 
  
  # Adj <- Matrix::bdiag(Adj_1,Adj_1) %>% as.matrix()
  
  model_data <- model_data[,use_col]
  colnames(model_data) <- c('time','aD','bD','cD','aR1','bR1','cR1','aR2','bR2','cR2')
  
  model_data <- as.data.frame(model_data)
  
  # colnames(model_data) <- c('time',
  #                           'aD','bD','cD','AD','BD','CD','SD',
  #                           'aR1','bR1','cR1','AR1','BR1','CR1','SR1',
  #                           'aR2','bR2','cR2','AR2','BR2','CR2','SR2')

  return(list(Data=model_data,Adj=Adj_1))
  
}



## Coupled food-chain

gen_and_J_5species <- function(tmax = 10000, tau = 10, targ_col = 3,dt=1/100){
  
  library(Matrix)
  
  burn <- 200
  
  # NOTE IN PAPER THAT THE INDICES ARE REVERSED.
  gamma0 <- 1
  kappa <- 1.2
  R0 <- 0.3
  xC1 <- 0.15
  yC1 <- 2.5
  C01 <- 0.5
  xP1 <- 0.1
  yP1 <- 3.2
  xC2 <- 0.15
  yC2 <- 2.0
  C02 <- 0.5
  xP2 <- 0.07
  yP2 <- 2.9

  dR <- function(R,C1,C2,P1,P2) gamma0*R*(1-R/kappa) - xC1*yC1*(C1*R)/(R+R0) - xC2*yC2*(C2*R)/(R+R0)
  dC1 <- function(R,C1,C2,P1,P2) xC1*yC1*(C1*R)/(R+R0) - xP1*yP1*(P1*C1)/(C1+C01) - xC1*C1
  dC2 <- function(R,C1,C2,P1,P2) xC2*yC2*(C2*R)/(R+R0) - xP2*yP2*(P2*C2)/(C2+C02) - xC2*C2
  dP1 <- function(R,C1,C2,P1,P2) xP1*yP1*(P1*C1)/(C1+C01) - xP1*P1
  dP2 <- function(R,C1,C2,P1,P2) xP2*yP2*(P2*C2)/(C2+C02) - xP2*P2
  
  dF <- function(R,C1,C2,P1,P2) c(dR(R,C1,C2,P1,P2), dC1(R,C1,C2,P1,P2), dC2(R,C1,C2,P1,P2),
                                  dP1(R,C1,C2,P1,P2), dP2(R,C1,C2,P1,P2))
  
  J <- function(R,C1,C2,P1,P2)
  {
    J = matrix(0,5,5)
    J[1,1] <- gamma0*(1-2*R/kappa) - ( xC1*yC1*C1 + xC2*yC2*C2 )*R0/(R+R0)^2    # dfR/dR
    J[1,2] <- -xC1*yC1*R/(R+R0)                                             # dfR/dC1
    J[1,3] <- -xC2*yC2*R/(R+R0)                                             # dfR/dC2
    J[2,1] <- xC1*yC1*C1*R0/(R+R0)^2                                        # dfC1/dR
    J[2,2] <- xC1*yC1*R/(R+R0) - xP1*yP1*P1*C01/(C1+C01)^2 - xC1            # dfC1/dC1
    J[2,4] <- -xP1*yP1*C1/(C1+C01)                                          # dfC1/dP1
    J[3,1] <- xC2*yC2*C2*R0/(R+R0)^2                                        # dfC2/dR
    J[3,3] <- xC2*yC2*R/(R+R0) - xP2*yP2*P2*C02/(C2+C02)^2 - xC2            # dfC2/dC2
    J[3,5] <- -xP2*yP2*C2/(C2+C02)                                          # dfC2/dP2
    J[4,2] <- xP1*yP1*P1*C01/(C1+C01)^2                                     # dfP1/dC1
    J[4,4] <- xP1*yP1*C1/(C1+C01) - xP1                                     # dfP1/dP1
    J[5,3] <- xP2*yP2*P2*C02/(C2+C02)^2                                     # dfP2/dC2
    J[5,5] <- xP2*yP2*C2/(C2+C02) - xP2                                     # dfP2/dP2
    
    return(J)
  }
  
  #>>>RUN BURN<<<
  
  Xi <- c(1,.5,.8,.7,.8)
  
  idex <- 0
  while(idex< burn*(1/dt)){
    
    idex  <- idex+1;
    Xi <- Xi + dt*do.call(dF,as.list(Xi))
    
  }
  
  #>>>RUN MODEL<<<
  d <- array(data = 0, dim = c(tmax/tau,6))
  colnames(d) <-c('time','R','C1','C2','P1','P2')
  d[1,] <- c(1,Xi)
  
  idex <- 0;
  tdex <- 2;
  
  EXP_out <- array(data = NaN, dim = c(tmax/tau,5))
  
  Jt <- vector("list",tau/dt)
  
  while(idex<=tmax*(1/dt)){
    
    idex  <- idex+1;
    Jt[[idex %% (tau/dt) + 1]] <- do.call(J,as.list(Xi)) # Calculate Jacobian of F(Xi)
    Xi <- Xi + dt*do.call(dF,as.list(Xi)) # Update Xi using Euler method
    
    if( (idex*dt) %% tau == 0 && tdex <= tmax/tau){
      
      Jsum <- expm(dt*as.matrix( Reduce( "+",Jt) ))
      # Jsum <- (dt*as.matrix( Reduce( "+",Jt) ))
      EXP_out[tdex-1,] <- Jsum[targ_col,] # The Jacobian that "got you" to X(t) is discrete J value at X(t-1)
      
      Jt <- vector("list",tau/dt)
      d[tdex,] <- c(tdex,Xi)
      # print(tdex)
      tdex <- tdex+1
      
    }
    
  }
  # print(tdex)
  
  Jsum <- expm(dt*as.matrix( Reduce( "+",Jt) ))
  EXP_out[tdex-1,] <- Jsum[targ_col,]
  
  colnames(EXP_out) <- map(1:5,~paste0("d",targ_col,"_d",.))
  
  return(list(data=as_tibble(d),J=as_tibble(EXP_out)))
}

gen_and_J_5species_stoc <- function(tmax = 10000, tau = 10, targ_col = 3,dt=1/100,sig=0.1){
  
  library(Matrix)
  
  burn <- 200
  
  # NOTE IN PAPER THAT THE INDICES ARE REVERSED.
  mu0 <- list(gamma0 = 1,
              kappa = 1.2,
              R0 = 0.3,
              xC1 = 0.15,
              yC1 = 2.5,
              C01 = 0.5,
              xP1 = 0.1,
              yP1 = 3.2,
              xC2 = 0.15,
              yC2 = 2.0,
              C02 = 0.5,
              xP2 = 0.07,
              yP2 = 2.9)
  
  get_mu <- function(sd) map(mu0,~ . + .*(rgamma(1,shape=1/(sd^2), rate = 1/(sd^2))))
  

  
  dF <- function(R,C1,C2,P1,P2,mu) {
    with(mu,{
           
           dR <- function(R,C1,C2,P1,P2) gamma0*R*(1-R/kappa) - xC1*yC1*(C1*R)/(R+R0) - xC2*yC2*(C2*R)/(R+R0)
           dC1 <- function(R,C1,C2,P1,P2) xC1*yC1*(C1*R)/(R+R0) - xP1*yP1*(P1*C1)/(C1+C01) - xC1*C1
           dC2 <- function(R,C1,C2,P1,P2) xC2*yC2*(C2*R)/(R+R0) - xP2*yP2*(P2*C2)/(C2+C02) - xC2*C2
           dP1 <- function(R,C1,C2,P1,P2) xP1*yP1*(P1*C1)/(C1+C01) - xP1*P1
           dP2 <- function(R,C1,C2,P1,P2) xP2*yP2*(P2*C2)/(C2+C02) - xP2*P2
           
         return(c( dR(R,C1,C2,P1,P2),
                   dC1(R,C1,C2,P1,P2),
                   dC2(R,C1,C2,P1,P2),
                   dP1(R,C1,C2,P1,P2),
                   dP2(R,C1,C2,P1,P2) ))
           }
         )
    }
  
  J <- function(R,C1,C2,P1,P2,mu)
  {with(mu,{
    Jmat = matrix(0,5,5)
    Jmat[1,1] <- gamma0*(1-2*R/kappa) - ( xC1*yC1*C1 + xC2*yC2*C2 )*R0/(R+R0)^2    # dfR/dR
    Jmat[1,2] <- -xC1*yC1*R/(R+R0)                                             # dfR/dC1
    Jmat[1,3] <- -xC2*yC2*R/(R+R0)                                             # dfR/dC2
    Jmat[2,1] <- xC1*yC1*C1*R0/(R+R0)^2                                        # dfC1/dR
    Jmat[2,2] <- xC1*yC1*R/(R+R0) - xP1*yP1*P1*C01/(C1+C01)^2 - xC1            # dfC1/dC1
    Jmat[2,4] <- -xP1*yP1*C1/(C1+C01)                                          # dfC1/dP1
    Jmat[3,1] <- xC2*yC2*C2*R0/(R+R0)^2                                        # dfC2/dR
    Jmat[3,3] <- xC2*yC2*R/(R+R0) - xP2*yP2*P2*C02/(C2+C02)^2 - xC2            # dfC2/dC2
    Jmat[3,5] <- -xP2*yP2*C2/(C2+C02)                                          # dfC2/dP2
    Jmat[4,2] <- xP1*yP1*P1*C01/(C1+C01)^2                                     # dfP1/dC1
    Jmat[4,4] <- xP1*yP1*C1/(C1+C01) - xP1                                     # dfP1/dP1
    Jmat[5,3] <- xP2*yP2*P2*C02/(C2+C02)^2                                     # dfP2/dC2
    Jmat[5,5] <- xP2*yP2*C2/(C2+C02) - xP2                                     # dfP2/dP2
    
    return(Jmat)})
  }
  
  #>>>RUN BURN<<<
  
  Xi <- c(1,.5,.8,.7,.8)
  
  idex <- 0
  while(idex< burn*(1/dt)){
    
    idex  <- idex+1;
    Xi <- Xi + dt*do.call(dF,c(as.list(Xi),mu=list(mu0)))
    
  }
  
  #>>>RUN MODEL<<<
  d <- array(data = 0, dim = c(tmax/tau,6))
  colnames(d) <-c('time','R','C1','C2','P1','P2')
  d[1,] <- c(1,Xi)
  
  idex <- 0;
  tdex <- 2;
  
  EXP_out <- array(data = NaN, dim = c(tmax/tau,5))
  
  Jt <- vector("list",tau/dt)
  
  while(idex<=tmax*(1/dt)){
    
    idex  <- idex+1;
    
    mu_i <- get_mu(sig)
    
    Jt[[idex %% (tau/dt) + 1]] <- do.call(J,c(as.list(Xi),mu=list(mu_i))) # Calculate Jacobian of F(Xi)
    Xi <- Xi + dt*do.call(dF,c(as.list(Xi),mu=list(mu_i))) # Update Xi using Euler method
    
    if( (idex*dt) %% tau == 0 && tdex <= tmax/tau){
      
      Jsum <- expm(dt*as.matrix( Reduce( "+",Jt) ))
      # Jsum <- (dt*as.matrix( Reduce( "%*%",Jt) ))
      # Jsum <- dt^length(Jt) * (as.matrix( Reduce( "%*%",(Jt)) ))
      EXP_out[tdex-1,] <- Jsum[targ_col,] # The Jacobian that "got you" to X(t) is discrete J value at X(t-1)
      
      Jt <- vector("list",tau/dt)
      d[tdex,] <- c(tdex,Xi)
      # print(tdex)
      tdex <- tdex+1
      
    }
    
  }
  # print(tdex)
  
  Jsum <- expm(dt*as.matrix( Reduce( "+",Jt) ))
  EXP_out[tdex-1,] <- Jsum[targ_col,]
  
  colnames(EXP_out) <- map(1:5,~paste0("d",targ_col,"_d",.))
  
  return(list(data=as_tibble(d),J=as_tibble(EXP_out)))
}
