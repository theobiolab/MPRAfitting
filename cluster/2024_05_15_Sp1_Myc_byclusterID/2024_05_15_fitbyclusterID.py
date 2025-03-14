import numpy as np
import sys,os
import pandas as pd
from functools import partial
import itertools
import json, glob
repobase="/users/romartinez/romartinez/repos/MPRAfitting/"
#repobase="/Users/rosamartinezcorral/OneDrive - CRG - Centre de Regulacio Genomica/papers/github_repos/MPRAfitting/"

sys.path.append(os.path.join(repobase,"bin"))

from functions_fractional_occupancy import fi_1sites, fi_2sites, fi_3sites, fi_4sites, fi_5sites, fi_6sites
from biophysmodel_utils import logfoldchange_from_avbinding_ratesdirectly_Hill, get_S_max
from utils_fit import run_genetic, get_parsetnames, get_meanabserrorperaffinity_avbinding, error_parset_avbinding_celltypedifbyx
from utils_fit import dataframe_from_bestpars
evaluate_parset_function=get_meanabserrorperaffinity_avbinding
fifunctions={1:fi_1sites, 2:fi_2sites, 3:fi_3sites,4:fi_4sites,5:fi_5sites,6:fi_6sites}



outfolder1="2024_05_15_byclusterID_"
jid=int(sys.argv[1])-1

seedinitlist=np.arange(100) #20
celltypes=["HSPCs"] #1
affinitygrouping=["afcat","affinitynum"] #2
TFlist=["Sp1","Myc"]#2
combis=list(itertools.product(seedinitlist,celltypes,affinitygrouping,TFlist))
seedinit,celltype,affinitygrouping,TF=combis[jid]

df_TF=pd.read_csv("../alldata_withsites_%sbycelltype.csv"%TF,index_col=0)

outfolder=outfolder1+"%s"%TF

if not os.path.isdir(outfolder):
    os.mkdir(outfolder)


clusterIDs=df_TF["clusterID"].unique()
columns_input=["affinity_site_1","affinity_site_2","affinity_site_3","affinity_site_4","affinity_site_5","affinity_site_6"]
col_toplot=affinitygrouping
columns1=["sum.biophys.affinity","mean.norm.adj","affinity_site_1","affinity_site_2","affinity_site_3","affinity_site_4","affinity_site_5","affinity_site_6"]

meandata=df_TF.groupby([affinitygrouping,"clusterID","nrepeats"])[columns1].apply(lambda x:x.mean()).reset_index()
#print("head of meandata")
#display(meandata.head(n=6))
inputs_outputs=[]
for clusterID in clusterIDs:
    data_condition=[]

    for nrepeats in [1,2,3,4,5,6]:

        mean=meandata[(meandata["nrepeats"]==nrepeats)&(meandata["clusterID"]==clusterID)]
        #display(mean.head(n=2))
        input_=mean[columns_input[0:nrepeats]].values
        output_=mean["mean.norm.adj"].values
        input_toplot=mean[col_toplot].values
        condition=["av","av",nrepeats,clusterID] #orientation,spacer,nrepeats,celltype
        data_condition.append([input_,output_,input_toplot,condition])
        #ar=np.hstack((input_,output_.reshape(3,1),input_toplot.reshape(3,1)))
        #np.savetxt(os.path.join(outfolder,"average3affcat_%s_%d.txt"%(TF,nrepeats)),ar)
    inputs_outputs.append(data_condition)

rates_affected=[0,1,2,3]
# Genetic Algorithm parameters:
POPULATION_SIZE = 500 #500
MAX_GENERATIONS = 80 #100

MUTSIGMA=1 #sigma
INDPB=0.25

P_CROSSOVER = 0.25  # probability for crossover
P_MUTATION = 0.25  # probability for mutating an individ

S_max=get_S_max(TF,pwmpath=os.path.join(repobase,"PWMs"))    
coop=False

nconditions=len(inputs_outputs)


parsetnames,idxs=get_parsetnames(rates_affected=rates_affected,nconditions=len(inputs_outputs))
idx1,idx2,idx3,idxs_conditions=idxs
MINV_7=-7
MAXV_7=7
MINV_3=-3 #20
MAXV_3=3 #0.05

#get bounds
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

#fitness function (in fact, error function, to be minimized)


args_fitnessfunction={"logfcfunction":logfoldchange_from_avbinding_ratesdirectly_Hill,"fifunctions":fifunctions,
                      "evaluate_parset":evaluate_parset_function,
      "idx1":idx1, "idx2":idx2, "idx3":idx3,"S_max":S_max,"coop":coop,"rates_affected":rates_affected,
      "inputs_outputs":inputs_outputs,"idxs_conditions":idxs_conditions,"nconditions":nconditions,
     "outerror":"inverse"}
error_partial=partial(error_parset_avbinding_celltypedifbyx,**args_fitnessfunction)
def fitnessfunc(pars):
    return error_partial(pars),

plotbestpartial=None #partial(plot_best,args_fitnessfunction=args_fitnessfunction)

pars_genetic={"POPULATION_SIZE":POPULATION_SIZE, "MAX_GENERATIONS": MAX_GENERATIONS, 
              "P_CROSSOVER": P_CROSSOVER,"P_MUTATION": P_MUTATION, "MUTSIGMA": MUTSIGMA, "INDPB": INDPB,
              "HALL_OF_FAME_SIZE": 3,
             "fitnessfunc": fitnessfunc,
             "seeds":[seedinit],
              "plot_fitness_evo":False, 
              "plotintermediates":False, 
              "plotbest":False, "plotbestfunc":plotbestpartial, "bounds":bounds}

best=run_genetic(**pars_genetic)
#print("best")
#print(best)
fitness,parset,seed,refined=best
best_condition={"jid":jid,"celltype":celltype,"affinitygrouping":affinitygrouping,"seed":int(seed),"fitness":fitness,"parset":",".join(list(map(str,parset))),"refined":refined}
with open("./%s/best_%d.json"%(outfolder,jid), "w") as outfile: 
    json.dump(best_condition, outfile)





