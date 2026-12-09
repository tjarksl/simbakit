// Stan function 

real log_stan_2TC_BPnd_fixed(real logK1, real logVnd, real logBPnd, 
                    real logk4, real logvB, real time,
                    real t0, 
                    real A, real B, real C, 
                    real alpha, real beta, real gamma,
                    real ti, real bloodval) {

    real K1;
    real k2;
    real k3;
    real k4;
    real Vnd;
    real BPnd;
    real vB;
    
    real Th1;
    real Th2;
    real Ph1;
    real Ph2;
    
    real tcorr;
    
    real pred;
    

    
    K1 = exp(logK1);
    Vnd = exp(logVnd);
    BPnd = exp(logBPnd);
    k4 = exp(logk4);
    vB = exp(logvB);
    
    k2 = K1 / Vnd;
    k3 = k4 * BPnd;
  
    Th1 = 0.5 * (k2 + k3 + k4 + sqrt((k2 + k3 + k4)^2 - 4 * k2 * k4));
    Th2 = 0.5 * (k2 + k3 + k4 - sqrt((k2 + k3 + k4)^2 - 4 * k2 * k4));

    Ph1 = (K1 * (Th1 - k3 - k4))/(Th1 - Th2);
    Ph2 = (K1 * (k3 + k4 - Th2))/(Th1 - Th2);
    
    tcorr = time - t0;
  
    pred =  // Tissue contribution
          (1-vB) * (
            (tcorr > 0) * (             // Before t0 equal to 0
              
              // Before t0+ti
              (tcorr < ti)*(1/ti)*(     
                conv_fengconv_2TC(tcorr     , A, B, C, alpha, beta, gamma, Th1, Th2, Ph1, Ph2)
              ) +
                
              // After t0+ti 
              (tcorr >= ti)*(1/ti)* (   
                conv_fengconv_2TC(tcorr     , A, B, C, alpha, beta, gamma, Th1, Th2, Ph1, Ph2) -
                conv_fengconv_2TC(tcorr - ti, A, B, C, alpha, beta, gamma, Th1, Th2, Ph1, Ph2)
              )
            )
          ) +
          // Blood contribution
          vB*bloodval;
       
  return(pred);
}
