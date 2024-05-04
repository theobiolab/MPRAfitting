import numpy as np

def fi_1sites(pars=[], S_i=[], S_max=1, coop=False,output="siteprob"):
    #output should be either siteprob or avbinding, although in this case it is the same
    if not output in ["siteprob", "avbinding"]:
        raise("fi_1sites called with wrong output (%s)"%output)
    if len(pars)==3:
        K_max, lambda_K, x=pars[0:3] #pars are in ln space. Assume shared for all conditions of a TF.
    else:
        K_max, lambda_K=pars[0:2]
        x=0 #already incorporated in K_max
    #Ks=K_max*np.exp((S_i-S_max)/lambda_K)
    lambda_K=np.exp(lambda_K)
    Ks=K_max+(S_i-S_max)/lambda_K #ln(Kmax*exp((Si-Smax)/lambdaK))
    K_1=Ks[0]
    
    
    
    x1=x #log(x)
    mu_0=0
    mu_1=x1+K_1

    mu_ar=np.array([mu_0,mu_1])
    prob_site=np.exp(mu_1)/(np.exp(mu_0)+np.exp(mu_1))
    returnvalue=prob_site
    return returnvalue

def fi_2sites(pars=[], S_i=[], S_max=1, coop=False,output="siteprob"):
    #output should be either siteprob or avbinding
    if not output in ["siteprob", "avbinding"]:
        raise("fi_2sites called with wrong output (%s)"%output)
    if len(pars)==3:
        K_max, lambda_K, x=pars[0:3] #pars are in ln space. Assume shared for all conditions of a TF.
    else:
        K_max, lambda_K=pars[0:2]
        x=0 #already incorporated in K_max
    #Ks=K_max*np.exp((S_i-S_max)/lambda_K)
    lambda_K=np.exp(lambda_K)
    Ks=K_max+(S_i-S_max)/lambda_K #ln(Kmax*exp((Si-Smax)/lambdaK))
    K_1,K_2=Ks
    
    
    if not coop:
        x1=x #log(x)
        x2=2*x  #log(x^2)
        mu_0=0
        mu_1=x1+K_1
        mu_2=x1+K_2
        mu_3=x2+K_1+K_2
        
        
    else:
        raise("fi_2sites not ready to deal with cooperativity")
        pass


        
    mu_ar=np.array([mu_0,mu_1,mu_2,mu_3])
    c=np.max(mu_ar)
    #print(mu_ar)
    #print(c)
    #print("mu_ar-c", mu_ar-c)
    y=c+np.log(np.sum(np.exp(mu_ar-c))) #log-sum-exp trick
    prob_ar=np.exp(mu_ar-y)
    #fractional occupancy of the sites: sum the mus that have that site bound
    if output=="siteprob":
        idxs_1= [1, 3]
        idxs_2= [2, 3]
    
        f1=np.sum(prob_ar[idxs_1])
        f2=np.sum(prob_ar[idxs_2])
        returnvalue=np.array([f1,f2])
    elif output=="avbinding":
        idxs_1=[1,2]
        idxs_2=[3]
        f1=np.sum(prob_ar[idxs_1])
        f2=np.sum(prob_ar[idxs_2])
        returnvalue=np.sum([f1,2*f2])
    return returnvalue
def fi_3sites(pars=[], S_i=[], S_max=1, coop=False,output="siteprob"):
    #output should be either siteprob or avbinding
    if not output in ["siteprob", "avbinding"]:
        raise("fi_3sites called with wrong output (%s)"%output)
    if len(pars)==3:
        K_max, lambda_K, x=pars[0:3] #pars are in ln space. Assume shared for all conditions of a TF.
    else:
        K_max, lambda_K=pars[0:2]
        x=0 #already incorporated in K_max
    #Ks=K_max*np.exp((S_i-S_max)/lambda_K)
    lambda_K=np.exp(lambda_K)
    Ks=K_max+(S_i-S_max)/lambda_K #ln(Kmax*exp((Si-Smax)/lambdaK))
    K_1,K_2,K_3=Ks
    
    
    if not coop:
        x1=x #log(x)
        x2=2*x  #log(x^2)
        x3=3*x
        mu_0=0
        mu_1=x1+K_1
        mu_2=x1+K_2
        mu_3=x1+K_3
        mu_4=x2+K_1+K_2
        mu_5=x2+K_1+K_3
        mu_6=x2+K_2+K_3
        mu_7=x3+K_1+K_2+K_3
        
    else:
        raise("fi_3sites not ready to deal with cooperativity")
        pass


        
    mu_ar=np.array([mu_0,mu_1,mu_2,mu_3,mu_4,mu_5,mu_6,mu_7])
    c=np.max(mu_ar)
    #print(mu_ar)
    #print(c)
    #print("mu_ar-c", mu_ar-c)
    y=c+np.log(np.sum(np.exp(mu_ar-c))) #log-sum-exp trick
    prob_ar=np.exp(mu_ar-y)
    #fractional occupancy of the sites: sum the mus that have that site bound
    if output=="siteprob":
        idxs_1= [1, 4, 5, 7]
        idxs_2= [2, 4, 6, 7]
        idxs_3= [3, 5, 6, 7]
    
        f1=np.sum(prob_ar[idxs_1])
        f2=np.sum(prob_ar[idxs_2])
        f3=np.sum(prob_ar[idxs_3])
        returnvalue=np.array([f1,f2,f3])
    elif output=="avbinding":
        idxs_1=[1,2,3]
        idxs_2=[4,5,6]
        idxs_3=[7]
        f1=np.sum(prob_ar[idxs_1])
        f2=np.sum(prob_ar[idxs_2])
        f3=np.sum(prob_ar[idxs_3])
        returnvalue=np.sum([f1,2*f2,3*f3])

    return returnvalue

def fi_4sites(pars=[], S_i=[], S_max=1, coop=False,output="siteprob"):
    #output should be either siteprob or avbinding
    if not output in ["siteprob", "avbinding"]:
        raise("fi_4sites called with wrong output (%s)"%output)
    
    if len(pars)==3:
        K_max, lambda_K, x=pars[0:3] #pars are in ln space. Assume shared for all conditions of a TF.
    else:
        K_max, lambda_K=pars[0:2]
        x=0 #already incorporated in K_max
    #Ks=K_max*np.exp((S_i-S_max)/lambda_K)
    lambda_K=np.exp(lambda_K)
    Ks=K_max+(S_i-S_max)/lambda_K #ln(Kmax*exp((Si-Smax)/lambdaK))
    K_1,K_2,K_3,K_4=Ks
    
    
    if not coop:
        x1=x #log(x)
        x2=2*x  #log(x^2)
        x3=3*x
        x4=4*x 
        mu_0=0
        mu_1=x1+K_1
        mu_2=x1+K_2
        mu_3=x1+K_3
        mu_4=x1+K_4
        mu_5=x2+K_1+K_2
        mu_6=x2+K_1+K_3
        mu_7=x2+K_1+K_4
        mu_8=x2+K_2+K_3
        mu_9=x2+K_2+K_4
        mu_10=x2+K_3+K_4
        mu_11=x3+K_1+K_2+K_3
        mu_12=x3+K_1+K_2+K_4
        mu_13=x3+K_1+K_3+K_4
        mu_14=x3+K_2+K_3+K_4
        mu_15=x4+K_1+K_2+K_3+K_4

        
    else:
        pars_coop=parsfi[3:] #ln space
        K1=K_1
        K2=K_2
        K3=K_3
        K4=K_4
    
        w12=pars_coop[0]
        w13=pars_coop[1]
        w14=pars_coop[2]
        w23=pars_coop[3]
        w24=pars_coop[4]
        w34=pars_coop[5]
        w123=pars_coop[6]
        w124=pars_coop[7]
        w134=pars_coop[8]
        w234=pars_coop[9]
        w1234=pars_coop[10]


        mu_0=0 #log of mu
        mu_1=K1+x
        mu_2=K2+x
        mu_3=K3+x
        mu_4=K4+x
        x2=2*x
        mu_5=K1+K2+w12+x2
        mu_6=K1+K3+w13+x2
        mu_7=K1+K4+w14+x2
        mu_8=K2+K3+w23+x2
        mu_9=K2+K4+w24+x2
        mu_10=K3+K4+w34+x2
        x3=3*x
        mu_11=K1+K2+K3+w123+w23+x3
        mu_12=K1+K2+K4+w124+w24+x3
        mu_13=K1+K3+K4+w134+w34+x3
        mu_14=K2+K3+K4+w234+w34+x3
        x4=4*x
        mu_15=K1+K2+K3+K4+w1234+w234+w34+x4
    mu_ar=np.array([mu_0,mu_1,mu_2,mu_3,mu_4,mu_5,mu_6,mu_7,mu_8,mu_9,mu_10,mu_11,mu_12,mu_13,mu_14,mu_15])
    c=np.max(mu_ar)
    #print(mu_ar)
    #print(c)
    #print("mu_ar-c", mu_ar-c)
    y=c+np.log(np.sum(np.exp(mu_ar-c))) #log-sum-exp trick
    prob_ar=np.exp(mu_ar-y)
    #fractional occupancy of the sites: sum the mus that have that site bound
    if output=="siteprob":
        idxs_1= [1, 5, 6, 7, 11, 12, 13, 15]
        idxs_2= [2, 5, 8, 9, 11, 12, 14, 15]
        idxs_3= [3, 6, 8, 10, 11, 13, 14, 15]
        idxs_4= [4, 7, 9, 10, 12, 13, 14, 15]
    
        f1=np.sum(prob_ar[idxs_1])
        f2=np.sum(prob_ar[idxs_2])
        f3=np.sum(prob_ar[idxs_3])
        f4=np.sum(prob_ar[idxs_4])
        returnvalue=np.array([f1,f2,f3,f4])
    elif output=="avbinding":
        idxs_1=[1,2,3,4]
        idxs_2=[5,6,7,8,9,10]
        idxs_3=[11,12,13,14]
        idxs_4=[15]
        f1=np.sum(prob_ar[idxs_1])
        f2=np.sum(prob_ar[idxs_2])
        f3=np.sum(prob_ar[idxs_3])
        f4=np.sum(prob_ar[idxs_4])
        returnvalue=np.sum([f1,2*f2,3*f3,4*f4])

    return returnvalue

def fi_5sites(pars=[], S_i=[], S_max=1, coop=False, output="siteprob"):
    if not output in ["siteprob", "avbinding"]:
        raise("fi_5sites called with wrong output (%s)"%output)
    
    if len(pars)==3:
        K_max, lambda_K, x=pars[0:3] #pars are in ln space. Assume shared for all conditions of a TF.
    else:
        K_max, lambda_K=pars[0:2]
        x=0 #already incorporated in K_max
    #Ks=K_max*np.exp((S_i-S_max)/lambda_K)
    lambda_K=np.exp(lambda_K)
    Ks=K_max+(S_i-S_max)/lambda_K #ln(Kmax*exp((Si-Smax)/lambdaK))
    K_1,K_2,K_3,K_4,K_5=Ks
    
    if coop:
        raise("not fully prepared tor run with coop 5")
        pars_coop=parsfi[3:] #ln space
    
        w12=pars_coop[0]
        w13=pars_coop[1]
        w14=pars_coop[2]
        w15=pars_coop[3]
        w23=pars_coop[4]
        w24=pars_coop[5]
        w25=pars_coop[6]
        w34=pars_coop[7]
        w35=pars_coop[8]
        w45=pars_coop[9]
        w123=pars_coop[10]
        w124=pars_coop[11]
        w125=pars_coop[12]
        w134=pars_coop[13]
        w135=pars_coop[14]
        w145=pars_coop[15]
        w234=pars_coop[16]
        w235=pars_coop[17]
        w245=pars_coop[18]
        w345=pars_coop[19]
        w1234=pars_coop[20]
        w1235=pars_coop[20]
        w1245=pars_coop[21]
        w1345=pars_coop[22]
        w2345=pars_coop[23]
        w12345=pars_coop[24]
    else:
        x1=x
        x2=2*x
        x3=3*x
        x4=4*x
        x5=5*x
        mu_0=0 #log of mu
        mu_1=x1+K_1
        mu_2=x1+K_2
        mu_3=x1+K_3
        mu_4=x1+K_4
        mu_5=x1+K_5
        mu_6=x2+K_1+K_2
        mu_7=x2+K_1+K_3
        mu_8=x2+K_1+K_4
        mu_9=x2+K_1+K_5
        mu_10=x2+K_2+K_3
        mu_11=x2+K_2+K_4
        mu_12=x2+K_2+K_5
        mu_13=x2+K_3+K_4
        mu_14=x2+K_3+K_5
        mu_15=x2+K_4+K_5
        mu_16=x3+K_1+K_2+K_3
        mu_17=x3+K_1+K_2+K_4
        mu_18=x3+K_1+K_2+K_5
        mu_19=x3+K_1+K_3+K_4
        mu_20=x3+K_1+K_3+K_5
        mu_21=x3+K_1+K_4+K_5
        mu_22=x3+K_2+K_3+K_4
        mu_23=x3+K_2+K_3+K_5
        mu_24=x3+K_2+K_4+K_5
        mu_25=x3+K_3+K_4+K_5
        mu_26=x4+K_1+K_2+K_3+K_4
        mu_27=x4+K_1+K_2+K_3+K_5
        mu_28=x4+K_1+K_2+K_4+K_5
        mu_29=x4+K_1+K_3+K_4+K_5
        mu_30=x4+K_2+K_3+K_4+K_5
        mu_31=x5+K_1+K_2+K_3+K_4+K_5
        
    
        mu_ar=np.array([mu_0,mu_1,mu_2,mu_3,mu_4,mu_5,mu_6,mu_7,mu_8,mu_9,mu_10,mu_11,mu_12,mu_13,mu_14,mu_15,mu_16,mu_17,mu_18,mu_19,mu_20,mu_21,mu_22,mu_23,mu_24,mu_25,mu_26,mu_27,mu_28,mu_29,mu_30,mu_31])
        c=np.max(mu_ar)
        #print(mu_ar)
        #print(c)
        #print("mu_ar-c", mu_ar-c)
        y=c+np.log(np.sum(np.exp(mu_ar-c))) #log-sum-exp trick
        prob_ar=np.exp(mu_ar-y)
        if output=="siteprob":
            idxs_1= [1, 6, 7, 8, 9, 16, 17, 18, 19, 20, 21, 26, 27, 28, 29, 31]
            idxs_2= [2, 6, 10, 11, 12, 16, 17, 18, 22, 23, 24, 26, 27, 28, 30, 31]
            idxs_3= [3, 7, 10, 13, 14, 16, 19, 20, 22, 23, 25, 26, 27, 29, 30, 31]
            idxs_4= [4, 8, 11, 13, 15, 17, 19, 21, 22, 24, 25, 26, 28, 29, 30, 31]
            idxs_5= [5, 9, 12, 14, 15, 18, 20, 21, 23, 24, 25, 27, 28, 29, 30, 31]
        
            f1=np.sum(prob_ar[idxs_1])
            f2=np.sum(prob_ar[idxs_2])
            f3=np.sum(prob_ar[idxs_3])
            f4=np.sum(prob_ar[idxs_4])
            f5=np.sum(prob_ar[idxs_5])
            returnvalue=np.array([f1,f2,f3,f4,f5])
        elif output=="avbinding":
            idxs_1=[1,2,3,4,5]
            idxs_2=[6,7,8,9,10,11,12,13,14,15]
            idxs_3=[16,17,18,19,20,21,22,23,24,25]
            idxs_4=[26,27,28,29,30]
            idxs_5=[31]
            f1=np.sum(prob_ar[idxs_1])
            f2=np.sum(prob_ar[idxs_2])
            f3=np.sum(prob_ar[idxs_3])
            f4=np.sum(prob_ar[idxs_4])
            f5=np.sum(prob_ar[idxs_5])
            returnvalue=np.sum([f1,2*f2,3*f3,4*f4,5*f5])

    return returnvalue
        
    
def fi_6sites(pars=[], S_i=[], S_max=1, coop=False, output="siteprob"):
    if not output in ["siteprob", "avbinding"]:
        raise("fi_6sites called with wrong output (%s)"%output)
    
    if len(pars)==3:
        K_max, lambda_K, x=pars[0:3] #pars are in ln space. Assume shared for all conditions of a TF.
    else:
        K_max, lambda_K=pars[0:2]
        x=0 #already incorporated in K_max
    #Ks=K_max*np.exp((S_i-S_max)/lambda_K)
    lambda_K=np.exp(lambda_K)
    Ks=K_max+(S_i-S_max)/lambda_K #ln(Kmax*exp((Si-Smax)/lambdaK))
    K_1,K_2,K_3,K_4,K_5,K_6=Ks
    
    if coop:
        raise("not fully prepared tor run with coop 6")
    else:
        x1=x
        x2=2*x
        x3=3*x
        x4=4*x
        x5=5*x
        x6=6*x
        mu_0=0
        mu_1=x1+K_1
        mu_2=x1+K_2
        mu_3=x1+K_3
        mu_4=x1+K_4
        mu_5=x1+K_5
        mu_6=x1+K_6
        mu_7=x2+K_1+K_2
        mu_8=x2+K_1+K_3
        mu_9=x2+K_1+K_4
        mu_10=x2+K_1+K_5
        mu_11=x2+K_1+K_6
        mu_12=x2+K_2+K_3
        mu_13=x2+K_2+K_4
        mu_14=x2+K_2+K_5
        mu_15=x2+K_2+K_6
        mu_16=x2+K_3+K_4
        mu_17=x2+K_3+K_5
        mu_18=x2+K_3+K_6
        mu_19=x2+K_4+K_5
        mu_20=x2+K_4+K_6
        mu_21=x2+K_5+K_6
        mu_22=x3+K_1+K_2+K_3
        mu_23=x3+K_1+K_2+K_4
        mu_24=x3+K_1+K_2+K_5
        mu_25=x3+K_1+K_2+K_6
        mu_26=x3+K_1+K_3+K_4
        mu_27=x3+K_1+K_3+K_5
        mu_28=x3+K_1+K_3+K_6
        mu_29=x3+K_1+K_4+K_5
        mu_30=x3+K_1+K_4+K_6
        mu_31=x3+K_1+K_5+K_6
        mu_32=x3+K_2+K_3+K_4
        mu_33=x3+K_2+K_3+K_5
        mu_34=x3+K_2+K_3+K_6
        mu_35=x3+K_2+K_4+K_5
        mu_36=x3+K_2+K_4+K_6
        mu_37=x3+K_2+K_5+K_6
        mu_38=x3+K_3+K_4+K_5
        mu_39=x3+K_3+K_4+K_6
        mu_40=x3+K_3+K_5+K_6
        mu_41=x3+K_4+K_5+K_6
        mu_42=x4+K_1+K_2+K_3+K_4
        mu_43=x4+K_1+K_2+K_3+K_5
        mu_44=x4+K_1+K_2+K_3+K_6
        mu_45=x4+K_1+K_2+K_4+K_5
        mu_46=x4+K_1+K_2+K_4+K_6
        mu_47=x4+K_1+K_2+K_5+K_6
        mu_48=x4+K_1+K_3+K_4+K_5
        mu_49=x4+K_1+K_3+K_4+K_6
        mu_50=x4+K_1+K_3+K_5+K_6
        mu_51=x4+K_1+K_4+K_5+K_6
        mu_52=x4+K_2+K_3+K_4+K_5
        mu_53=x4+K_2+K_3+K_4+K_6
        mu_54=x4+K_2+K_3+K_5+K_6
        mu_55=x4+K_2+K_4+K_5+K_6
        mu_56=x4+K_3+K_4+K_5+K_6
        mu_57=x5+K_1+K_2+K_3+K_4+K_5
        mu_58=x5+K_1+K_2+K_3+K_4+K_6
        mu_59=x5+K_1+K_2+K_3+K_5+K_6
        mu_60=x5+K_1+K_2+K_4+K_5+K_6
        mu_61=x5+K_1+K_3+K_4+K_5+K_6
        mu_62=x5+K_2+K_3+K_4+K_5+K_6
        mu_63=x6+K_1+K_2+K_3+K_4+K_5+K_6
        mu_ar=np.array([mu_0,mu_1,mu_2,mu_3,mu_4,mu_5,mu_6,mu_7,mu_8,mu_9,mu_10,mu_11,mu_12,mu_13,mu_14,mu_15,mu_16,mu_17,mu_18,mu_19,mu_20,mu_21,mu_22,mu_23,mu_24,mu_25,mu_26,mu_27,mu_28,mu_29,mu_30,mu_31,mu_32,mu_33,mu_34,mu_35,mu_36,mu_37,mu_38,mu_39,mu_40,mu_41,mu_42,mu_43,mu_44,mu_45,mu_46,mu_47,mu_48,mu_49,mu_50,mu_51,mu_52,mu_53,mu_54,mu_55,mu_56,mu_57,mu_58,mu_59,mu_60,mu_61,mu_62,mu_63])
        c=np.max(mu_ar)
        #print(mu_ar)
        #print(c)
        #print("mu_ar-c", mu_ar-c)
        y=c+np.log(np.sum(np.exp(mu_ar-c))) #log-sum-exp trick
        prob_ar=np.exp(mu_ar-y)
        #fractional occupancy of the sites: sum the mus that have that site bound
        if output=="siteprob":
            idxs_1= [1, 7, 8, 9, 10, 11, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 57, 58, 59, 60, 61, 63]
            idxs_2= [2, 7, 12, 13, 14, 15, 22, 23, 24, 25, 32, 33, 34, 35, 36, 37, 42, 43, 44, 45, 46, 47, 52, 53, 54, 55, 57, 58, 59, 60, 62, 63]
            idxs_3= [3, 8, 12, 16, 17, 18, 22, 26, 27, 28, 32, 33, 34, 38, 39, 40, 42, 43, 44, 48, 49, 50, 52, 53, 54, 56, 57, 58, 59, 61, 62, 63]
            idxs_4= [4, 9, 13, 16, 19, 20, 23, 26, 29, 30, 32, 35, 36, 38, 39, 41, 42, 45, 46, 48, 49, 51, 52, 53, 55, 56, 57, 58, 60, 61, 62, 63]
            idxs_5= [5, 10, 14, 17, 19, 21, 24, 27, 29, 31, 33, 35, 37, 38, 40, 41, 43, 45, 47, 48, 50, 51, 52, 54, 55, 56, 57, 59, 60, 61, 62, 63]
            idxs_6= [6, 11, 15, 18, 20, 21, 25, 28, 30, 31, 34, 36, 37, 39, 40, 41, 44, 46, 47, 49, 50, 51, 53, 54, 55, 56, 58, 59, 60, 61, 62, 63]

            f1=np.sum(prob_ar[idxs_1])
            f2=np.sum(prob_ar[idxs_2])
            f3=np.sum(prob_ar[idxs_3])
            f4=np.sum(prob_ar[idxs_4])
            f5=np.sum(prob_ar[idxs_5])
            f6=np.sum(prob_ar[idxs_6])
            returnvalue=np.array([f1,f2,f3,f4,f5,f6])
        elif output=="avbinding":
            idxs_1=[1, 2, 3, 4, 5, 6]
            idxs_2=[7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21]
            idxs_3=[22,23,24,25,26,27,28,29,30,31,32,33,34,35,36,37,38,39,40,41]
            idxs_4= [42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56]
            idxs_5=[57,58,59,60,61,62]
            idxs_6=[63]
            f1=np.sum(prob_ar[idxs_1])
            f2=np.sum(prob_ar[idxs_2])
            f3=np.sum(prob_ar[idxs_3])
            f4=np.sum(prob_ar[idxs_4])
            f5=np.sum(prob_ar[idxs_5])
            f6=np.sum(prob_ar[idxs_6])
            returnvalue=np.sum([f1,2*f2,3*f3,4*f4,5*f5,6*f6])

        return returnvalue