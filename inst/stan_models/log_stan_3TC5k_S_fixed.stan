// Stan function 

real log_stan_3TC5k_S_fixed(real logK1, real logVnd, real logBPp, 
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
    
    k2 = (K1 - kTRAP * BPp)/Vnd;
    k3 = BPp * (k4 + kTRAP)/Vnd;
    KI = K1 * k3 * kTRAP / (k2 * k4 + k2 * kTRAP + k3 * kTRAP);
  
    Th1 = 0.5 * (k2 + k3 + k4 + kTRAP + sqrt((k2 + k3 + k4 + kTRAP)^2 - 4 * (k2 * k4 + k2 * kTRAP + k3 * kTRAP)));
    Th2 = 0.5 * (k2 + k3 + k4 + kTRAP - sqrt((k2 + k3 + k4 + kTRAP)^2 - 4 * (k2 * k4 + k2 * kTRAP + k3 * kTRAP)));

    Ph1 = (K1 * (k3 + k4 + kTRAP - Th1) - KI * Th2)/(Th2 - Th1);
    Ph2 = (K1 * (Th2 - k3 - k4 - kTRAP) + KI * Th1)/(Th2 - Th1);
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