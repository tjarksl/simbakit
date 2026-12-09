// Analytic convolution of the FengConv
// (Feng AIF convolved with the boxcar frame window; A, B, C, alpha, beta, gamma)
// with the IRF of the 3TC model (Th*, Ph*).
// Returns the frame-averaged tissue concentration.

real conf_fengconv_3TC(real time, real A, real B, real C, 
                       real alpha, real beta, real gamma, 
                       real Th1, real Th2, real Th3, 
                       real Ph1, real Ph2, real Ph3) {
     
     real integ;
                
     integ = -((A*(1 - exp(-(alpha*time)))*Ph1)/(alpha*(alpha - Th1)^2)) - 
             (A*Ph1*(1 - (1 + alpha*time)/exp(alpha*time)))/(alpha*(alpha - Th1)^2) + 
             (B*(1 - exp(-(alpha*time)))*Ph1)/(alpha*(alpha - Th1)) + 
             (C*(1 - exp(-(alpha*time)))*Ph1)/(alpha*(alpha - Th1)) + 
             (A*(1 - exp(-(time*Th1)))*Ph1)/((alpha - Th1)^2*Th1) -
             (B*(1 - exp(-(time*Th1)))*Ph1)/((alpha - Th1)*Th1) - 
             (C*(1 - exp(-(time*Th1)))*Ph1)/((alpha - Th1)*Th1) + 
             (B*(1 - exp(-(time*Th1)))*Ph1)/((beta - Th1)*Th1) + 
             (C*(1 - exp(-(time*Th1)))*Ph1)/((gamma - Th1)*Th1) + 
             (A*Ph1*(1 - (1 + alpha*time)/exp(alpha*time))*Th1)/(alpha^2*(alpha - Th1)^2) +
             (B*(1 - exp(-(beta*time)))*Ph1)/(beta*(-beta + Th1)) + 
             (C*(1 - exp(-(gamma*time)))*Ph1)/(gamma*(-gamma + Th1)) - 
             (A*(1 - exp(-(alpha*time)))*Ph2)/(alpha*(alpha - Th2)^2) - 
             (A*Ph2*(1 - (1 + alpha*time)/exp(alpha*time)))/(alpha*(alpha - Th2)^2) + 
             (B*(1 - exp(-(alpha*time)))*Ph2)/(alpha*(alpha - Th2)) +
             (C*(1 - exp(-(alpha*time)))*Ph2)/(alpha*(alpha - Th2)) + 
             (A*(1 - exp(-(time*Th2)))*Ph2)/((alpha - Th2)^2*Th2) - 
             (B*(1 - exp(-(time*Th2)))*Ph2)/((alpha - Th2)*Th2) - 
             (C*(1 - exp(-(time*Th2)))*Ph2)/((alpha - Th2)*Th2) + 
             (B*(1 - exp(-(time*Th2)))*Ph2)/((beta - Th2)*Th2) + 
             (C*(1 - exp(-(time*Th2)))*Ph2)/((gamma - Th2)*Th2) +
             (A*Ph2*(1 - (1 + alpha*time)/exp(alpha*time))*Th2)/(alpha^2*(alpha - Th2)^2) + 
             (B*(1 - exp(-(beta*time)))*Ph2)/(beta*(-beta + Th2)) + 
             (C*(1 - exp(-(gamma*time)))*Ph2)/(gamma*(-gamma + Th2)) - 
             (A*(1 - exp(-(alpha*time)))*Ph3)/(alpha*(alpha - Th3)^2) - 
             (A*Ph3*(1 - (1 + alpha*time)/exp(alpha*time)))/(alpha*(alpha - Th3)^2) +
             (B*(1 - exp(-(alpha*time)))*Ph3)/(alpha*(alpha - Th3)) + 
             (C*(1 - exp(-(alpha*time)))*Ph3)/(alpha*(alpha - Th3)) + 
             (A*(1 - exp(-(time*Th3)))*Ph3)/((alpha - Th3)^2*Th3) - 
             (B*(1 - exp(-(time*Th3)))*Ph3)/((alpha - Th3)*Th3) - 
             (C*(1 - exp(-(time*Th3)))*Ph3)/((alpha - Th3)*Th3) + 
             (B*(1 - exp(-(time*Th3)))*Ph3)/((beta - Th3)*Th3) +
             (C*(1 - exp(-(time*Th3)))*Ph3)/((gamma - Th3)*Th3) + 
             (A*Ph3*(1 - (1 + alpha*time)/exp(alpha*time))*Th3)/(alpha^2*(alpha - Th3)^2) + 
             (B*(1 - exp(-(beta*time)))*Ph3)/(beta*(-beta + Th3)) + 
             (C*(1 - exp(-(gamma*time)))*Ph3)/(gamma*(-gamma + Th3));
               
     return(integ);
}