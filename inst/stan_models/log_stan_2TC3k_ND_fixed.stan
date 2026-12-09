// Stan function 

real log_stan_2TC3k_ND_fixed(real logK1, real logVnd,
                    real logkTRAP, real logvB, real time,
                    real t0, 
                    real A, real B, real C, 
                    real alpha, real beta, real gamma,
                    real ti, real bloodval) {

    real K1;
    real k2;
    real ktrap;
    real Vnd;
    real vB;
    
    real Th1;
    real Ph1;
    real Ph2;
    
    real tcorr;
    
    real pred;
    

    
    K1 = exp(logK1);
    Vnd = exp(logVnd);
    vB = exp(logvB);
    kTRAP = exp(logkTRAP);
    
    k2 = K1 / Vnd - kTRAP;
  
    Th1 = k2 + kTRAP;

    Ph1 = (K1 * k2)/(k2 + kTRAP);
    Ph2 = (K1 * kTRAP)/(k2 + kTRAP);
    
    tcorr = time - t0;
  
    pred =  // Tissue contribution
          (1-vB) * (
            (tcorr > 0) * (             // Before t0 equal to 0
              
              // Before t0+ti
              (tcorr < ti)*(1/ti)*(     
                conv_fengconv_2TC3k(tcorr     , A, B, C, alpha, beta, gamma, Th1, Ph1, Ph2)
              ) +
                
              // After t0+ti 
              (tcorr >= ti)*(1/ti)* (   
                conv_fengconv_2TC3k(tcorr     , A, B, C, alpha, beta, gamma, Th1, Ph1, Ph2) -
                conv_fengconv_2TC3k(tcorr - ti, A, B, C, alpha, beta, gamma, Th1, Ph1, Ph2)
              )
            )
          ) +
          // Blood contribution
          vB*bloodval;
       
  return(pred);
}