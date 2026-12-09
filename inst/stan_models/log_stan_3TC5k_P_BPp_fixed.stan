// Stan function 

real log_stan_3TC5k_P_BPp_fixed(real logK1, real logVnd, real logBPp, 
                    real logk4, real logkTRAP, real logvB, real time,
                    real t0, 
                    real A, real B, real C, 
                    real alpha, real beta, real gamma,
                    real ti, real bloodval) {

    real K1;
    real k2;
    real k3;
    real k4;
    real kTRAP;
    real KI;
    real Vnd;
    real BPp;
    real vB;
    
    real Th1;
    real Th2;
    real Ph1;
    real Ph2;
    real Ph3;
    
    real tcorr;
    
    real pred;
    
    K1 = exp(logK1);
    Vnd = exp(logVnd);
    BPp = exp(logBPp);
    k4 = exp(logk4);
    vB = exp(logvB);
    kTRAP = exp(logkTRAP);
    
    k2 = K1 / Vnd;
    k3 = (k4 * BPp)/Vnd;
    KI = kTRAP;
  
    Th1 = 0.5 * (k2 + k3 + k4 - sqrt((k2 + k3 + k4)^2 - 4 * k2 * k4));
    Th2 = 0.5 * (k2 + k3 + k4 + sqrt((k2 + k3 + k4)^2 - 4 * k2 * k4));

    Ph1 = (K1 * (k3 + k4 - Th1))/(Th2 - Th1);
    Ph2 = (K1 * (Th2 - k3 - k4))/(Th2 - Th1);
    Ph3 = KI;
    
    tcorr = time - t0;
  
    pred =  // Tissue contribution
          (1-vB) * (
            (tcorr > 0) * (             // Before t0 equal to 0
              
              // Before t0+ti
              (tcorr < ti)*(1/ti)*(     
                conv_fengconv_3TC5k(tcorr       , A, B, C, alpha, beta, gamma, 
                                 Th1, Th2, Ph1, Ph2, Ph3)
              ) +
                
              // After t0+ti 
              (tcorr >= ti)*(1/ti)* (   
                conv_fengconv_3TC5k(tcorr       , A, B, C, alpha, beta, gamma, 
                                 Th1, Th2, Ph1, Ph2, Ph3) -
                  conv_fengconv_3TC5k(tcorr - ti, A, B, C, alpha, beta, gamma, 
                                 Th1, Th2, Ph1, Ph2, Ph3)
              )
            )
          ) +
          // Blood contribution
          vB*bloodval;
       
  return(pred);
}
