// Analytic convolution of the FengConv
// (Feng AIF convolved with the boxcar frame window; A, B, C, alpha, beta, gamma)
// with the IRF of the 1TC model (Th*, Ph*).
// Returns the frame-averaged tissue concentration.

real conv_fengconv_1TC(real time, real A, real B, real C,
                        real alpha, real beta, real gamma,
                        real Th1, real Ph1){
                          
     real integ;
            
     integ = Ph1*(B*((alpha - beta)/(alpha*beta*Th1) + (-alpha + beta)/(exp(time*Th1)*Th1*(-alpha + Th1)*(-beta + Th1)) - 
             1/(exp(alpha*time)*(alpha^2 - alpha*Th1)) + 1/(exp(beta*time)*beta^2 - beta*Th1))) +
             C*((alpha - gamma)/(alpha*gamma*Th1) + (-alpha + gamma)/(exp(time*Th1)*Th1*(-alpha + Th1)*(-gamma + Th1)) - 
             1/(exp(alpha*time)*(alpha^2 - alpha*Th1)) + 1/(exp(gamma*time)*(gamma^2 - gamma*Th1))) +
             (A*(exp(time*Th1)*(-1 + exp(alpha*time))*Th1^2 - alpha*exp(time*Th1)*Th1*(-2 + 2*exp(alpha*time) + time*Th1) + 
             alpha^2*(-exp(alpha*time) + exp(time*(alpha + Th1)) +
             exp(time*Th1)*time*Th1)))/(alpha^2*exp(time*(alpha + Th1))*(alpha - Th1)^2*Th1));
                   
     return(integ);
}