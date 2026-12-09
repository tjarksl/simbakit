// Analytic convolution of the FengConv
// (Feng AIF convolved with the boxcar frame window; A, B, C, alpha, beta, gamma)
// with the IRF of the 3TC-5k model (Th*, Ph*).
// Returns the frame-averaged tissue concentration.

real conv_fengconv_3TC5k(real time, real A, real B, real C, 
                       real alpha, real beta, real gamma, 
                       real Th1, real Th2, real Ph1, real Ph2, real Ph3) {
     
     real integ;
                
     integ = (B*(1 - exp(-(alpha*time)))*Ph3)/alpha^2 + (C*(1 - exp(-(alpha*time)))*Ph3)/alpha^2 + (A*(-1 + exp(-(alpha*time)))*Ph3)/alpha^3 + 
             (B*(-1 + exp(-(beta*time)))*Ph3)/beta^2 + (C*(-1 + exp(-(gamma*time)))*Ph3)/gamma^2 + (A*Ph3*time)/alpha^2 - (B*Ph3*time)/alpha + (B*Ph3*time)/beta - 
             (C*Ph3*time)/alpha + (C*Ph3*time)/gamma - (A*Ph3*(1 - (1 + alpha*time)/exp(alpha*time)))/alpha^3 - (A*(1 - exp(-(alpha*time)))*Ph1)/(alpha*(alpha-Th1)^2) - 
             (A*Ph1*(1 - (1 + alpha*time)/exp(alpha*time)))/(alpha*(alpha-Th1)^2) + (B*(1 - exp(-(alpha*time)))*Ph1)/(alpha*(alpha - Th1)) + 
             (C*(1 - exp(-(alpha*time)))*Ph1)/(alpha*(alpha - Th1)) + (A*(1 - exp(-(time*Th1)))*Ph1)/((alpha-Th1)^2*Th1) - 
             (B*(1 - exp(-(time*Th1)))*Ph1)/((alpha - Th1)*Th1) - (C*(1 - exp(-(time*Th1)))*Ph1)/((alpha - Th1)*Th1) + (B*(1 - exp(-(time*Th1)))*Ph1)/((beta - Th1)*Th1) + 
             (C*(1 - exp(-(time*Th1)))*Ph1)/((gamma - Th1)*Th1) + (A*Ph1*(1 - (1 + alpha*time)/exp(alpha*time))*Th1)/(alpha^2*(alpha-Th1)^2) + 
             (B*(1 - exp(-(beta*time)))*Ph1)/(beta*(-beta + Th1)) + (C*(1 - exp(-(gamma*time)))*Ph1)/(gamma*(-gamma + Th1)) - 
             (A*(1 - exp(-(alpha*time)))*Ph2)/(alpha*(alpha-Th2)^2) - (A*Ph2*(1 - (1 + alpha*time)/exp(alpha*time)))/(alpha*(alpha-Th2)^2) + 
             (B*(1 - exp(-(alpha*time)))*Ph2)/(alpha*(alpha - Th2)) + (C*(1 - exp(-(alpha*time)))*Ph2)/(alpha*(alpha - Th2)) + 
             (A*(1 - exp(-(time*Th2)))*Ph2)/((alpha-Th2)^2*Th2) - (B*(1 - exp(-(time*Th2)))*Ph2)/((alpha - Th2)*Th2) - (C*(1 - exp(-(time*Th2)))*Ph2)/((alpha - Th2)*Th2) + 
             (B*(1 - exp(-(time*Th2)))*Ph2)/((beta - Th2)*Th2) + (C*(1 - exp(-(time*Th2)))*Ph2)/((gamma - Th2)*Th2) + 
             (A*Ph2*(1 - (1 + alpha*time)/exp(alpha*time))*Th2)/(alpha^2*(alpha-Th2)^2) + (B*(1 - exp(-(beta*time)))*Ph2)/(beta*(-beta + Th2)) + 
             (C*(1 - exp(-(gamma*time)))*Ph2)/(gamma*(-gamma + Th2));
               
     return(integ);
}