// Stan function 

real log_stan_3TC5k_P_BPp_mixture(real logK1, real logVnd, real logBPp, real logk4,
                    real logkTRAP, real logvB,
                    real logBPpdiff, real logk4diff, real logkTRAPdiff,
                    real prophigh, real proplow,
                    real time,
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
    
    real Th1low;
    real Th2low;
    real Ph1low;
    real Ph2low;
    real Ph3low;

    real tcorr;

    real predhigh;
    real predlow;
    real pred;
    
    real BPplow;
    real k4low;
    real k3low;
    real kTRAPlow;
    real KIlow;
    

    K1 = exp(logK1);
    Vnd = exp(logVnd);
    vB = exp(logvB);

    // High
    BPp = exp(logBPp);
    k4 = exp(logk4);
    kTRAP = exp(logkTRAP);


    k2 = K1 / Vnd;
    k3 = (k4 * BPp)/Vnd;
    KI = kTRAP;
  
    Th1 = 0.5 * (k2 + k3 + k4 - sqrt((k2 + k3 + k4)^2 - 4 * k2 * k4));
    Th2 = 0.5 * (k2 + k3 + k4 + sqrt((k2 + k3 + k4)^2 - 4 * k2 * k4));

    Ph1 = (K1 * (k3 + k4 - Th1))/(Th2 - Th1);
    Ph2 = (K1 * (Th2 - k3 - k4))/(Th2 - Th1);
    Ph3 = KI;
    
    
    // Low
    BPplow = exp(logBPp + logBPpdiff);
    k4low = exp(logk4 + logk4diff);
    kTRAPlow = exp(logkTRAP + logkTRAPdiff);
    
    k3low = (k4low * BPplow)/Vnd;
    KIlow = kTRAPlow;
    
    Th1low = 0.5 * (k2 + k3low + k4low - sqrt((k2 + k3low + k4low)^2 - 4 * k4low * k2));
    Th2low = 0.5 * (k2 + k3low + k4low + sqrt((k2 + k3low + k4low)^2 - 4 * k4low * k2));

    Ph1low = (K1 * (k3low + k4low - Th1low))/(Th2low - Th1low);
    Ph2low = (K1 * (Th2low - k3low - k4low))/(Th2low - Th1low);
    Ph3low = KIlow;


    tcorr = time - t0;

    predhigh =  // Tissue contribution for high-affinity
      (1-vB) * (
        (tcorr > 0) * (             // Before t0 equal to 0
      
          // Before t0+ti
          (tcorr < ti)*(1/ti)*(
            conv_fengconv_3TC5k(tcorr     , A, B, C, alpha, beta, gamma,
                             Th1, Th2, Ph1, Ph2,Ph3)
          ) +
  
          // After t0+ti
          (tcorr >= ti)*(1/ti)* (
            conv_fengconv_3TC5k(tcorr     , A, B, C, alpha, beta, gamma,
                             Th1, Th2, Ph1, Ph2, Ph3) -
            conv_fengconv_3TC5k(tcorr - ti, A, B, C, alpha, beta, gamma,
                             Th1, Th2, Ph1, Ph2, Ph3)
          )
        ) 
      ) +
    // Blood contribution for high-affinity
    vB *  bloodval;
    
    predlow =  // Tissue contribution for low-affinity
      (1-vB) * (
        (tcorr > 0) * (             // Before t0 equal to 0

          // Before t0+ti
          (tcorr < ti)*(1/ti)*(
            conv_fengconv_3TC5k(tcorr     , A, B, C, alpha, beta, gamma,
                             Th1low, Th2low, Ph1low, Ph2low, Ph3low)
          ) +
  
          // After t0+ti
          (tcorr >= ti)*(1/ti)* (
            conv_fengconv_3TC5k(tcorr     , A, B, C, alpha, beta, gamma,
                             Th1low, Th2low, Ph1low, Ph2low, Ph3low) -
            conv_fengconv_3TC5k(tcorr - ti, A, B, C, alpha, beta, gamma,
                             Th1low, Th2low, Ph1low, Ph2low, Ph3low)
          )
        )
    ) +
  // Blood contribution for low-affinity
  vB *  bloodval;

  pred = ( prophigh * predhigh ) + ( proplow * predlow );

  return(pred);
}
