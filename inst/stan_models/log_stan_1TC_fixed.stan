// Stan function 

real log_stan_1TC_fixed(real logK1, real logVt, 
                    real logvB, real time,
                    real t0, 
                    real A, real B, real C, 
                    real alpha, real beta, real gamma,
                    real ti, real bloodval) {

    real K1;
    real Vt;
    real vB;
    
    real Th1;
    real Ph1;
    
    real tcorr;
    
    real pred;
    

    
    K1 = exp(logK1);
    Vt = exp(logVt);
    vB = exp(logvB);
    
    Th1 = K1 / Vt;
    Ph1 = K1;
    
    // Th1 = k2, Ph1 = K1
    
    tcorr = time - t0;
  
    pred =  // Tissue contribution
          (1-vB) * (
            (tcorr > 0) * (             // Before t0 equal to 0
              
              // Before t0+ti
              (tcorr < ti)*(1/ti)*(     
                  feng_fenconv_1TC(tcorr     , A, B, C, alpha, beta, gamma, Th1, Ph1)
              ) +
                
              // After t0+ti 
              (tcorr >= ti)*(1/ti)* (
                  feng_fenconv_1TC(tcorr     , A, B, C, alpha, beta, gamma, Th1, Ph1) -
                  feng_fenconv_1TC(tcorr - ti, A, B, C, alpha, beta, gamma, Th1, Ph1)
              )
            )
          ) +
          // Blood contribution
          vB*bloodval;
       
  return(pred);
}