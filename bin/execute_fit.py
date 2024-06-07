import sys
import os

def execute_allfit(repobase=repobase),

sys.path.append(os.path.join(repobase,"bin"))
from functions_fractional_occupancy import fi_1sites, fi_2sites, fi_3sites, fi_4sites, fi_5sites, fi_6sites
from biophysmodel_utils import logfoldchange_from_avbinding_ratesdirectly_Hill, get_S_max
from utils_fit import myES, get_meanabserrorperaffinity_avbinding, error_parset_avbinding_celltypedifbyx

fifunctions={1:fi_1sites, 2:fi_2sites, 3:fi_3sites,4:fi_4sites,5:fi_5sites,6:fi_6sites}


evaluate_parset_function=get_meanabserrorperaffinity_avbinding





rates_affected=[0,1,2,3]
ncelltypes=3 #treat each spacing as a cell type, so we can have affinities change by a given factor
nrepeatslist=[1,2,3,4,5,6]

#outfname="./output/%s_%d_%d_%d.out"%(outerror,ncelltypes,len(repeatslist),seed)
#outfh=open(outfname,"w")
rates_affected_str="-".join(list(map(str,rates_affected)))
repeats_str="-".join(list(map(str,nrepeatslist)))


folder="./2024_04_paper/2024_05_02_Elk1data_tofitav/"
TF="Elk1"
inputs_outputs=[]
for spacer in [4,10,20]:
    data_condition=[]
    for nrepeats in nrepeatslist:
        ar=np.loadtxt(os.path.join(folder,"average3affcat_%s_%d_%d.txt"%(TF, nrepeats, spacer)))
        input_=ar[:,:nrepeats]
        output_=ar[:,-2]
        input_toplot=ar[:,-1]

        condition=["av",spacer,nrepeats,"av"]
        data_condition.append([input_,output_,input_toplot,condition])
    inputs_outputs.append(data_condition) 


S_max=get_S_max(TF,pwmpath=os.path.join(repobase,"PWMs"))
print(S_max)
coop=False
nk=len(rates_affected)
idx1=2 #number of occupancy pars: K_max, lambda_K
idx2=idx1+4 #idx1+number of globalcyclepars "k_1", "k_m1", "k_2","k_3"
idx3=idx2+3*len(rates_affected) 

nconditions=len(inputs_outputs)
last_idx=idx3
idxs_conditions=[last_idx]
parsetnames=["K_max","lambda_K","k_1", "k_m1", "k_2","k_3"]
for rate in range(nk):
    parsetnames.extend(["K_r%d"%rate, "n_r%d"%rate, "fc_r%d"%rate])
for c in range(nconditions): #emulate the spacing effect as a change in effective concentration
    nlambdascondition=1
    idxs_conditions.append(last_idx+nlambdascondition)
    last_idx+=nlambdascondition
    #for site in range(1,max(nrepeats_data_list)+1):
    parsetnames.extend(["x_c%d"%c])
    
print("idxs_conditions:",",".join(list(map(str,idxs_conditions))))
print("parsetnames:",",".join(parsetnames))
#print(len(parsetnames))
MINV_7=7
MAXV_7=7
MINV_3=-3 #20
MAXV_3=3 #0.05
bounds=[]
for name in parsetnames:
    if name=="lambda_K":
        bounds.append([-1,1])
    elif name.startswith("n"):
        bounds.append([MINV_3,MAXV_3])
    else:
        bounds.append([MINV_7,MAXV_7])
print("bounds:",bounds)
for x in zip(parsetnames,bounds):
    print(x)