import numpy as np
import pandas as pd
import os
from scipy.special import logsumexp





def get_S_max(TF,prior=0.25, pwmpath="./"):
    PWM_matrix=np.loadtxt(os.path.join(pwmpath,"%s.csv"%TF),delimiter=",") #row: letter
    max_probs=np.max(PWM_matrix,axis=0)
    S=np.sum(np.log(max_probs/prior))
    return S

def logfoldchange_from_occupancy(globalpars=[], TFpars=[], occupancy=[], rates_affected=[0,1,2,3]):
    #LIKELY DOES NOT MAKE TOO MUCH SENSE
    #this is the first function that I used but probably the c should be the same for all rates. 
    #note that this model assumes linear effect of the TF on activation energy factor change, without saturation of the effect. 
    #In the function logfoldchange_from_avbinding_rates saturation is implemented, plus average binding is used. A similar M-M kind of curve could be used here.

    #length of globalpars: nratescycle*2 (ci, thetai) for all rates of the cycle. These determine the average of the pol cycle so should be shared among all TFs
    #c1, theta1, cm1, thetam1, c2, theta2, c3, theta3=globalpars
    #TFpars are the coeffficients of the linear combination linking occupancy state to effect on activation energy
    #order of TFpars: lambda_r1_s1, lambda_r2_s1, lambda_r1_s2... first the lambdas for one site, then for the second...
    #occupancy is an array of occupancy probabilities. Can be state-specific or site-specific, depending on the model
    #rates_affected: should be indexes: 0: k1, 1: km1, 2: k2, 3:k3. Indexes of the rates that can be modified by the TFs
    
    
    #globalpars=np.exp(globalpars) #explore in ln space
    #TFpars=np.exp(TFpars) #TF pars must be positive or negative to allow for increases and decreases in activation energy SO NO LOG SAMPLED
    nocc=len(occupancy) #number of occupancy states
    nk=len(rates_affected)
    nratescycle=4 #we could explore other cycles but the 3-state cycle with the first transition reversible should be enough
    
    ksTF=[] #ln of rates of pol cycle when TF is present in the system
    ks0=[] #ln of basal rates of pol cycle
    j=0
    for i in range(nratescycle):#for each rate there is a c and theta parameter. This should be shared among all TFs
        log_c,log_theta=globalpars[2*i:2*i+2]
        #print("c", c, "theta", theta)
        k_i=log_c-np.exp(log_theta) #log(c*exp(-theta))=log(c)+log(exp(-theta))=log(c)-theta #basal rate, unaffected by TF
        ks0.append(k_i)
        if i in rates_affected:
            lambdas=TFpars[j::nk] #lambda values for that rate, for all possible sites in the data (up to 6). Note that these are assumed to be sampled in the natural scale, not log
            lambdas=lambdas[0:nocc] #restrict to the sites that matter here e.g. 4 if this is for the 4 site data
            #note that this model assumes linear effect, without saturation of the effect. In the function logfoldchange_from_avbinding_rates saturation is implemented, plus average binding is used. 
            j+=1
            N_i=np.sum(occupancy*lambdas) #assume effect on activation energy is a linear combination of the occupancy states. Can be positive or negative
            theta_TF=np.exp(log_theta)-N_i #if N_i is negative: increase in activation energy
            k_i=log_c-theta_TF #higher theta-> lower k_i 
        ksTF.append(k_i)
    #print("ks0", ks0)
    #print("ksTF", ksTF)
    k1,km1,k2,k3=ks0
    #(k3*k1*k2)/(km1*k3+k2*k3+k1*k3+k1*k2
    output0=np.exp(k3+k1+k2)/(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2)) #division by 0 should not happen because we have bounds on c and theta
    k1,km1,k2,k3=ksTF 
    outputTF=np.exp(k3+k1+k2)/(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2)+1e-15) #avoid division by 0. 
    #if output0<1e-15:
    #    print("small output 0", output0, km1)
    if outputTF<1e-3:
        return -100 #avoid working with super small values which can lead to spurious results. 
    else:
        return np.log(outputTF/(output0+1e-10)) #avoid division by 0. log fold change


def logfoldchange_from_avbinding_rates(globalpars=[], TFpars=[], avbinding=1, rates_affected=[0,1,2,3]):
    
    #length of globalpars: theta_i + c
    #TFpars are the factors by which the bound TFs modulate each rate. Length=3*len(rates_affected)
    #avbinding is average number of TF molecules bound on DNA
    #rates_affected: should be indexes: 0: k1, 1: km1, 2: k2, 3:k3. Indexes of the rates that can be modified by the TFs
    
    
    #globalpars=np.exp(globalpars) #explore in ln space
    #
    
    nk=len(rates_affected)
    nratescycle=4 #we could explore other cycles but the 3-state cycle with the first transition reversible should be enough
    ksTF=[] #ln of rates of pol cycle when TF is present in the system
    ks0=[] #ln of basal rates of pol cycle
    j=0
    log_c=globalpars[-1]
    
    for i in range(nratescycle):#for each rate there is a c and theta parameter. This should be shared among all TFs
        log_theta=globalpars[i]
        theta=np.exp(log_theta)
        #print("c", c, "theta", theta)
        k_i=log_c-theta #log(c*exp(-theta))=log(c)+log(exp(-theta))=log(c)-theta #basal rate, unaffected by TF
        ks0.append(k_i)
        if i in rates_affected:
            #assume that the activation energy is a function of the TF bound as theta_TF=theta+ftheta;
            #ftheta=sign*alpha*avbinding/(K+avbinding). If alpha>0, increase in theta with more TF, if less than 0, decrease in theta. Small alpha: small increase/decrease. Large alpha: large increase/decrease
            #this function enables saturation
            log_alpha,log_K,signed=TFpars[3*j:3*j+3]
            ftheta=np.sign(signed)*np.exp(log_alpha)*avbinding/(np.exp(log_K)+avbinding)  #np.sign(alpha) so that for alpha<1 it is a repressive curve
            j+=1
            theta_TF=theta+ftheta
            k_i=log_c-(theta_TF) #higher theta (higher activation energy): lower rate k_i
        ksTF.append(k_i)
    #print("ks0", ks0)
    #print("ksTF", ksTF)
    k1,km1,k2,k3=ks0 #log of ks
    #(k3*k1*k2)/(km1*k3+k2*k3+k1*k3+k1*k2
    #output0=np.exp(k3+k1+k2)/(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2)) #division by 0 should not happen because we have bounds on c and theta
    log_den=logsumexp([km1+k3,k2+k3,k1+k3,k1+k2]) #log(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2))
    log_output0=k1+k2+k3-log_den #log_output0=log(k1*k2*k3)-log(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2))
    
    k1,km1,k2,k3=ksTF  #log of ks
    log_den=logsumexp([km1+k3,k2+k3,k1+k3,k1+k2])
    log_outputTF=k1+k2+k3-log_den
    #if output0<1e-15:
    #    print("small output 0", output0, km1)
    #if outputTF<1e-3:
    #    #print("output less 1e-3", outputTF)
    #    return -100 #avoid working with super small values which can lead to spurious results. 
    #else:
    return log_outputTF-log_output0 

def logfoldchange_from_avbinding_rates_Hill(globalpars=[], TFpars=[], avbinding=1, rates_affected=[0,1,2,3],tolerance_low=1e-15, tolerance_high=1e15):
    
    #nonlinear function with saturation to a max or min value for the effect that the TF has on the activation energy of the transition.
    #length of globalpars: theta_i + c
    #TFpars are the parameters that determine the facotor by which the bound TFs modulate each rate. 3 parameters per rate. Length=3*len(rates_affected)
    #avbinding is average number of TF molecules bound on DNA
    #rates_affected: should be indexes: 0: k1, 1: km1, 2: k2, 3:k3. Indexes of the rates that can be modified by the TFs
    
    
    
    
    nk=len(rates_affected)
    nratescycle=4 #we could explore other cycles but the 3-state cycle with the first transition reversible should be enough
    ksTF=[] #ln of rates of pol cycle when TF is present in the system
    ks0=[] #ln of basal rates of pol cycle
    j=0
    log_c=globalpars[-1]
    
    for i in range(nratescycle):#for each rate there is a c and theta parameter. This should be shared among all TFs
        log_theta=globalpars[i]
        theta=np.exp(log_theta)
        #print("c", c, "theta", theta)
        k_i=log_c-theta #log(c*exp(-theta))=log(c)+log(exp(-theta))=log(c)-theta #basal rate, unaffected by TF
        ks0.append(k_i)
        if i in rates_affected:
            #assume that the activation energy is a function of the TF bound as theta_TF=theta+ftheta;
            #ftheta=sign*alpha*avbinding/(K+avbinding). If alpha>0, increase in theta with more TF, if less than 0, decrease in theta. Small alpha: small increase/decrease. Large alpha: large increase/decrease
            #this function enables saturation
            K,n,foldchange=np.exp(TFpars[3*j:3*j+3])
            theta_sat=theta*foldchange
            avb_n=avbinding**n
            K_n=K**n
            
            #print(avbinding, K, n, avb_n, K_n)
            #if np.isnan(avb_n):
            #    print("nan in avbn", avbinding, n)
            #if np.isnan(K_n):
            #    print("nan in K_n", K, n)

            if avb_n<tolerance_low or K_n>tolerance_high: #no average binding, or too large a threshold that we will always have 0
                f0=0
            elif np.isinf(avb_n):
                f0=1
            else:
                f0=avb_n/(K_n+avb_n)

            if np.isnan(f0):
                print("nan", avbinding, K, n, avb_n, K_n)

            #log_f=np.log(avbn)-np.log(K_n+avbn)
            
            if np.isinf(f0): #
                if f0>0:
                    print("inf f0, resetting to 1", f0, avbn, K_n)
                    f0=1.0
                else:
                    f0=0.0
                    print("inf f0, resetting to 0", f0, avbn, K_n)

            theta_TF=theta+(theta_sat-theta)*f0
            j+=1
            k_i=log_c-(theta_TF) #higher theta (higher activation energy): lower rate k_i
        ksTF.append(k_i)
    #print("ks0", ks0)
    #print("ksTF", ksTF)
    k1,km1,k2,k3=ks0 #log of ks
    #(k3*k1*k2)/(km1*k3+k2*k3+k1*k3+k1*k2
    #output0=np.exp(k3+k1+k2)/(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2)) #division by 0 should not happen because we have bounds on c and theta
    log_den=logsumexp([km1+k3,k2+k3,k1+k3,k1+k2]) #log(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2))
    log_output0=k1+k2+k3-log_den #log_output0=log(k1*k2*k3)-log(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2))
    
    k1,km1,k2,k3=ksTF  #log of ks
    log_den=logsumexp([km1+k3,k2+k3,k1+k3,k1+k2])
    log_outputTF=k1+k2+k3-log_den
    #if output0<1e-15:
    #    print("small output 0", output0, km1)
    #if outputTF<1e-3:
    #    #print("output less 1e-3", outputTF)
    #    return -100 #avoid working with super small values which can lead to spurious results. 
    #else:
    return log_outputTF-log_output0  


def logfoldchange_from_avbinding_ratesdirectly_Hill(globalpars=[], TFpars=[], avbinding=1, rates_affected=[0,1,2,3],tolerance_low=1e-15, tolerance_high=1e15):
    
    #nonlinear function with saturation to a max or min value for the effect that the TF has on the activation energy of the transition.
    #directly fit the transition rates and the change in them rather than going through the activation energy
    #length of globalpars: len(rates_affected)
    #TFpars are the parameters that determine the factor by which the bound TFs modulate each rate. 3 parameters per rate. Length=3*len(rates_affected)
    #avbinding is average number of TF molecules bound on DNA
    #rates_affected: should be indexes: 0: k1, 1: km1, 2: k2, 3:k3. Indexes of the rates that can be modified by the TFs
    
    
    
    
    nk=len(rates_affected)
    nratescycle=4 #we could explore other cycles but the 3-state cycle with the first transition reversible should be enough
    ksTF=[] #ln of rates of pol cycle when TF is present in the system
    ks0=globalpars #ln of basal rates of pol cycle
    j=0
    
    
    for i in range(nratescycle):#for each rate there is a c and theta parameter. This should be shared among all TFs
        log_k_i=globalpars[i] 
        k_i=np.exp(log_k_i)
        if i in rates_affected:
            #assume that the activation energy is a function of the TF bound as theta_TF=theta+ftheta;
            #ftheta=sign*alpha*avbinding/(K+avbinding). If alpha>0, increase in theta with more TF, if less than 0, decrease in theta. Small alpha: small increase/decrease. Large alpha: large increase/decrease
            #this function enables saturation
            K,n,foldchange=np.exp(TFpars[3*j:3*j+3])
            k_sat=k_i*foldchange
            avb_n=avbinding**n
            K_n=K**n
            
            #print(avbinding, K, n, avb_n, K_n)
            #if np.isnan(avb_n):
            #    print("nan in avbn", avbinding, n)
            #if np.isnan(K_n):
            #    print("nan in K_n", K, n)

            if avb_n<tolerance_low or K_n>tolerance_high: #no average binding, or too large a threshold that we will always have 0
                f0=0
            elif np.isinf(avb_n):
                f0=1
            else:
                f0=avb_n/(K_n+avb_n)

            if np.isnan(f0):
                print("nan", avbinding, K, n, avb_n, K_n)
                raise 

            #log_f=np.log(avbn)-np.log(K_n+avbn)
            
            if np.isinf(f0): #
                if f0>0:
                    print("inf f0, resetting to 1", f0, avbn, K_n)
                    f0=1.0
                else:
                    f0=0.0
                    print("inf f0, resetting to 0", f0, avbn, K_n)

            k_TF=k_i+(k_sat-k_i)*f0
            j+=1
            ksTF.append(np.log(k_TF))
        else:
            ksTF.append(log_k_i)
    #print("ks0", ks0)
    #print("ksTF", ksTF)
    k1,km1,k2,k3=ks0 #log of ks
    #(k3*k1*k2)/(km1*k3+k2*k3+k1*k3+k1*k2
    #output0=np.exp(k3+k1+k2)/(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2)) #division by 0 should not happen because we have bounds on c and theta
    log_den=logsumexp([km1+k3,k2+k3,k1+k3,k1+k2]) #log(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2))
    log_output0=k1+k2+k3-log_den #log_output0=log(k1*k2*k3)-log(np.exp(km1+k3)+np.exp(k2+k3)+np.exp(k1+k3)+np.exp(k1+k2))
    
    k1,km1,k2,k3=ksTF  #log of ks
    log_den=logsumexp([km1+k3,k2+k3,k1+k3,k1+k2])
    log_outputTF=k1+k2+k3-log_den
    #if output0<1e-15:
    #    print("small output 0", output0, km1)
    #if outputTF<1e-3:
    #    #print("output less 1e-3", outputTF)
    #    return -100 #avoid working with super small values which can lead to spurious results. 
    #else:
    return log_outputTF-log_output0        


    
         