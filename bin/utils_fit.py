import deap
from deap import base
from deap import creator
from deap import tools
from deap import algorithms


import random
import numpy as np
import matplotlib.pyplot as plt
import sys,os
import pandas as pd
from scipy.optimize import minimize


def get_parsetnames(rates_affected=None,nconditions=1):

    nk=len(rates_affected)
    parsetnames=["K_max","lambda_K","k_1", "k_m1", "k_2","k_3"]
    idx1=2 #number of occupancy pars: K_max, lambda_K
    idx2=idx1+4 #idx1+number of globalcyclepars "k_1", "k_m1", "k_2","k_3"
    idx3=idx2+3*len(rates_affected) 

    last_idx=idx3
    idxs_conditions=[last_idx]
    
    for rate in range(nk):
        parsetnames.extend(["K_r%d"%rate, "n_r%d"%rate, "fc_r%d"%rate])
    for c in range(nconditions): #emulate the spacing effect as a change in effective concentration
        nlambdascondition=1
        idxs_conditions.append(last_idx+nlambdascondition)
        last_idx+=nlambdascondition
        #for site in range(1,max(nrepeats_data_list)+1):
        parsetnames.extend(["x_c%d"%c])
    idxs=[idx1,idx2,idx3,idxs_conditions]
    return [parsetnames, idxs]



def get_parsetnames_affinitiesdirect(naffinities=None,rates_affected=None,nconditions=1):
    nk=len(rates_affected)
    idx1=naffinities-1 #number of occupancy pars: lowest affinity is 1 so it is not a parameter. The others are log fold increases in affinity. 
    idx2=idx1+4 #idx1+number of globalcyclepars "k_1", "k_m1", "k_2","k_3"
    idx3=idx2+3*len(rates_affected) 

    last_idx=idx3
    idxs_conditions=[last_idx]
    parsetnames=["Kaf%d"%i for i in range(1,naffinities)]+["k_1", "k_m1", "k_2","k_3"]
    for rate in range(nk):
        parsetnames.extend(["K_r%d"%rate, "n_r%d"%rate, "fc_r%d"%rate])
    for c in range(nconditions): #emulate the spacing effect as a change in effective concentration
        nlambdascondition=1
        idxs_conditions.append(last_idx+nlambdascondition)
        last_idx+=nlambdascondition
        #for site in range(1,max(nrepeats_data_list)+1):
        parsetnames.extend(["x_c%d"%c])
    idxs=[idx1,idx2,idx3,idxs_conditions]
    return [parsetnames, idxs]

#evaluate_parset_avbinding
def get_meanabserrorperaffinity_avbinding(input_, output_, occupancy_pars, globalcyclepars, TFcyclepars, rates_affected=[0],
                    fifunction=None,logfcfunction=None, coop=False, S_max=1,plot=False, input_toplot=None,ax=None,ax2=None,color="k",individualerror=False):
    #input_ is a 2D array: each row corresponds to a sequence, each column has the affinity of one of the sites. Rows should differ in affinity of sites
    #output_ is a 1D array: values corresponding to log fold change of expression for the sequences in input_
    #input_toplot: affinitynum values to use when plotting affinity and output
    
    E=0 #Error
    if individualerror:
        Elist=[]
    npoints=len(input_)
    all_outputs=[]
    all_fi=[]
    #range_=max(output_)-min(output_)
    for i in range(npoints):
        fi=fifunction(pars=occupancy_pars,S_i=input_[i],S_max=S_max,coop=coop,output="avbinding") #returns average number of bound molecules on DNA
        #fi=np.sum(fi)
        #print("input", input_[i], fi)
        output=logfcfunction(globalpars=globalcyclepars,TFpars=TFcyclepars,avbinding=fi,rates_affected=rates_affected)
        #print(i,output)
        error_i=np.abs(output-output_[i]) #/range_
        E+=error_i
        if individualerror:
            Elist.append(error_i) #individual error normalised to each range
        all_outputs.append(output)
        all_fi.append(fi)
    if plot:
        #print("output vals to plot", all_outputs)
        if not ax:
            fig,ax=plt.subplots(1,1,figsize=(5,4))
            executeshow=True
        else:
            executeshow=False
        ax.plot(input_toplot,output_,marker="D",label="data",color=color,linewidth=3,linestyle=":")
        ax.plot(input_toplot,all_outputs,marker="o",label="model",color=color,linewidth=2)
        ax2.plot(input_toplot,all_fi,color=color,linestyle="-.")
        ax2.set_ylabel("average binding")
        ax.set_xlabel("affinity")
        ax.set_ylabel("log fc")
        ax.legend()
        if executeshow:
            plt.show()
                    
            
    E=E/npoints #mean absolute error of log fold change

    if individualerror:
        E=E+np.max(Elist)
    return E

#convert to (E,) for fitness
#fitness_parset_avbinding_celltypedifbyx
def error_parset_avbinding_celltypedifbyx(individual,S_max=1,coop=False,rates_affected=[],logfcfunction=None, evaluate_parset=None,fifunctions={},
                   inputs_outputs=[], nconditions=0, means=[],
                   idx1=0, idx2=0, idx3=0, idxs_conditions=[],plot=False,plotparset=False,nrow=1,ncol=1,parsetnames=[],outerror="inverse",individualerror=False):
    ar=np.asarray(individual)
    global_occupancy_pars=ar[0:idx1] #note that now the TF concentration is for each condition, because conditions correspond to celltypes
    globalcyclepars=ar[idx1:idx2]
    globalTFcyclepars=ar[idx2:idx3]
    #print("occupancy_pars", occupancy_pars)
    #print("globalcyclepars", globalcyclepars)
    E=[]
    if plot:
        fig,axes=plt.subplots(nrow,ncol,sharex=True, sharey=True,figsize=(4*ncol,4*nrow))
        if nrow>1:
            axes=axes.flatten()
            
        elif ncol==1:
            axes=[axes]
        axes2=[ax.twinx() for ax in axes]
        
    for c in range(nconditions):
        if plot:
            ax=axes[c]
            ax2=axes2[c]
        else:
            ax=None
            ax2=None
        data_for_condition=inputs_outputs[c] #contains the list of data for each number of repeats for that condition
        if nconditions>1:
            TFconc=ar[idxs_conditions[c]:idxs_conditions[c+1]] #this is the TF concentration
            occupancy_pars=np.concatenate((global_occupancy_pars,TFconc))
        else:
            occupancy_pars=global_occupancy_pars #if only a single condition, absorb TFconc into Kmax so less parameters to fit
        TFcyclepars=globalTFcyclepars
        #print("TFcyclepars", TFcyclepars)
        for nr_dataset in data_for_condition:
            input_, output_, ip, condition=nr_dataset
            orientation, spacer, nrepeats, celltype=condition
            if nrepeats==1:
                fifunction=fifunctions[1]
                color="navy"
            elif nrepeats==2:
                fifunction=fifunctions[2]
                color="blue"
            elif nrepeats==3:
                fifunction=fifunctions[3]
                color="cyan"
            elif nrepeats==4:
                fifunction=fifunctions[4]
                color="lightgreen"
            elif nrepeats==5:
                fifunction=fifunctions[5]
                color="green"
            elif nrepeats==6:
                fifunction=fifunctions[6]
                color="olive"
            else:
                raise ValueError("Wrong nrepeats")
            error=evaluate_parset(input_,output_,occupancy_pars, globalcyclepars, TFcyclepars,fifunction=fifunction,logfcfunction=logfcfunction,
                                  coop=coop,rates_affected=rates_affected,S_max=S_max,plot=plot,input_toplot=ip,ax=ax,ax2=ax2,color=color,individualerror=individualerror)
            if len(means)==nconditions:
                mean_trend=means[c]
                ax.plot(ip,mean_trend,color="lightgray",linewidth=3)
            E.append(error)
            if plot:
                ax.set_title(celltype)
                ax.legend([])
    if plotparset:
        plt.tight_layout()
        plt.show()
        allpars=ar
        fig,ax=plt.subplots(1,1,figsize=(15,3))
        ax.plot(range(len(allpars)),allpars)
        if len(parsetnames)>0:
            ax.set_xticks(range(len(parsetnames)))
            ax.set_xticklabels(parsetnames,rotation=90)
        ax.set_xlabel("parameter")
        ax.set_ylabel("ln(value)")
        plt.show()
    E=np.mean(E) #average error per condition and nrepeats
    
    return E




def myES(pop,tools,toolbox,lambda_=10,checkboundsfunc=None,ngen=1,niters_inject=10, n_inject=10,
         sigma_gmut=1,niters_red_sigma=1, min_sigma=0.5, factor_red=0.9,indpb=0.1,min_indpb=0.1, 
         hoffile=None,statsfile=None,halloffame=None,stats=None,verbose=False, ngen_tol=100, epsilon_tol=0.1, nprint=50):
    #pick for mutation: the best lambda_ individuals, as well as lambda_ individuals at random
    #every niters_inject: replace the worst n_inject individuals by new random ones, to keep diversity
    popsize=len(pop)
    population=pop
    logbook = tools.Logbook()
    logbook.header = ['gen', 'nevals'] + (stats.fields if stats else [])

    # Evaluate the individuals with an invalid fitness
    invalid_ind = [ind for ind in population if not ind.fitness.valid]
    fitnesses = toolbox.map(toolbox.evaluate, invalid_ind)
    for ind, fit in zip(invalid_ind, fitnesses):
        ind.fitness.values = fit

    if halloffame is not None:
        halloffame.update(population)
    
    record = stats.compile(population) if stats else {}
    logbook.record(gen=0, nevals=len(invalid_ind), **record)
    if verbose:
        print(logbook.stream)

    # Begin the generational process

    for gen in range(1, ngen + 1):
        if int(gen)%niters_red_sigma==0:
        	#reduce the standard deviation of the mutation and the probability of mutating a parameter
            sigma_gmut=max(min_sigma,sigma_gmut*factor_red)
            indpb=max(min_indpb,indpb*factor_red)
            #print(gen,"new sigma", sigma_gmut, "new indpb", indpb)
            toolbox.register("mutate", tools.mutGaussian, mu=0, sigma=sigma_gmut,indpb=indpb)
            toolbox.decorate("mutate", checkboundsfunc(1))
        if int(gen)%niters_inject==0:
            #print("injecting new individuals")
            #replace the worst n_inject individuals by new ones, to keep diversity

            #first create n_inject individuals
            new=toolbox.populationCreator(n_inject)
            fitnesses = toolbox.map(toolbox.evaluate, new)
            for ind, fit in zip(new, fitnesses):
                ind.fitness.values = fit
            
            new_population=new
            #the population now becomes these individuals and the rest of the population minus the n_inject worst
            fitnesses=[ind.fitness.values[0] for ind in population]
            argsort=np.argsort(fitnesses)[::-1] #will sort best to worse
            final=popsize-n_inject #pick all minus n_inject from previous population, leave out the worst
            idxs=argsort[0:final] #pick the best
            for i in idxs:
                new_population.append(population[i])
            population[:]=new_population #the population now has the worst n_inject individuals replaced by new ones
            

        # Select the next generation individuals
        #idxs=np.random.choice(np.arange(popsize),size=popsize) #this if we just wanted to mutate all
        
        fitnesses=[ind.fitness.values[0] for ind in population]
        argsort=np.argsort(fitnesses)[::-1][0:lambda_] #pick the best lambda_ individuals. 
        idxs_top=list(argsort) #indices corresponding to the best lambda_ individuals
        idxs_withouttop=[i for i in range(popsize) if not i in idxs_top ]
        if len(idxs_withouttop)>0:
            idxs=list(np.random.choice(idxs_withouttop,size=lambda_,replace=False)) #choose lambda_ more individuals at random, excluding the ones already picked up
            idxs.extend(idxs_top) #idxs of the individuals selected for mutation
        else: #if lambda_==popsize
        	idxs=idxs_top
        
        #print("population size is", popsize, "len is", len(population), "len of idxs is", len(idxs))
        
        new_population=[population[i] for i in range(popsize) if not (i in idxs) ] #the non-selected individuals pass on to the next one
        #fitnesses=[ind.fitness.values[0] for ind in new_population]
        
        parents=[population[i] for i in idxs]
        parental_fitnesses=[ind.fitness.values[0] for ind in parents]
        offspring=[toolbox.clone(population[i]) for i in idxs]
        
        # Vary the pool of individuals
        #offspring = algorithms.varAnd(offspring, toolbox,0, mutpb) #RMC only mutation
        for i in range(len(offspring)):
            if True: #random.random() < mutpb:
                offspring[i], = toolbox.mutate(offspring[i])
                del offspring[i].fitness.values
          
        # Evaluate the individuals with an invalid fitness
        invalid_ind = [ind for ind in offspring if not ind.fitness.valid]
        offspring_fitnesses = toolbox.map(toolbox.evaluate, invalid_ind)
        for ind, fit in zip(invalid_ind, offspring_fitnesses):
            ind.fitness.values = fit
        
        
        #replace the parents only if the offspring has higher fitness
        offspring_fitnesses=[ind.fitness.values[0] for ind in offspring]
        best_ind=[parents[i] if (parental_fitnesses[i]>offspring_fitnesses[i]) else offspring[i] for i in range(len(offspring))]
        new_population.extend(best_ind)
        
            
        #good_offspring=[]
        #good_offspring.extend(halloffame.items)
        #now select the top from population and offspring
        #allind=population+offspring
        #allfitness=[ind.fitness.values[0] for ind in allind]
        #argsort=np.argsort(allfitness)[::-1] #will sort from best to worse
        #final=popsize
        #idxs=argsort[0:final] #pick the best
        #for i in idxs:
        #    good_offspring.append(allind[i])

        # Update the hall of fame with the generated individuals
        #offspring=good_offspring
        #halloffame.update(offspring)
        halloffame.update(new_population)

        # Replace the current population by the offspring
        population[:] = new_population

        # Append the current generation statistics to the logbook
        record = stats.compile(population) if stats else {}
        logbook.record(gen=gen, nevals=len(invalid_ind), **record)

        
        
        #RMC modification
        if gen%nprint==0:
            if hoffile:
                for ind in range(0,len(halloffame)):
                    parset=",".join(list(map(str,halloffame[ind])))
                    hoffile.write("%d; %d; %s; %g;\n" % (gen,ind,parset, halloffame[ind].fitness.values[0]))
                    hoffile.flush()
            if statsfile:
                maxFitnessValues, meanFitnessValues = logbook.select("max", "avg")
                statsfile.write("%d; %g; %g;\n"%(gen, maxFitnessValues[-1],meanFitnessValues[-1]))
                statsfile.flush()
        

        if verbose:
            print(logbook.stream)

        if gen>ngen_tol:
            maxFitnessValues = np.asarray(logbook.select("max"))
            fitchange=(maxFitnessValues[-ngen_tol]-maxFitnessValues[-1])/maxFitnessValues[-ngen_tol]
            if fitchange<epsilon_tol:
                print("terminating")
                break

    #RMC modification
    if hoffile:
        for ind in range(0,len(population)):
            parset=",".join(list(map(str,population[ind])))
            hoffile.write("#%d; %d; %s; %g;\n" % (gen,ind,parset, population[ind].fitness.values[0]))
        hoffile.flush()

    return population, logbook

def run_genetic(bounds=None,POPULATION_SIZE=10,MAX_GENERATIONS=10, 
              P_CROSSOVER=0.1, P_MUTATION=0.1,MUTSIGMA=1,INDPB=0.25,HALL_OF_FAME_SIZE = 10,fitnessfunc=None,  TOURNSIZE=3,
              plot_fitness_evo=True, plotintermediates=True, plotbest=True, printbest=True,plotbestfunc=None,seeds=None, cxbin=False,etacxbin=0):
    """fitnessfunc is in fact a function to be minimized"""
    
    def checkBounds(a):
        def decorator(func):
            def wrapper(*args, **kargs):
                offspring = func(*args, **kargs)
                for child in offspring:
                    for i in range(len(child)):
                        min_,max_=bounds[i]
                        if child[i] > max_:
                            child[i] = max_
                        elif child[i] < min_:
                            child[i] = min_
                return offspring
            return wrapper
        return decorator



    
    toolbox = base.Toolbox() 
    toolbox.register("evaluate", fitnessfunc) # fitness calculation (error, to be minimized)
    creator.create("FitnessMin", base.Fitness, weights=(-1.0,)) # define a single objective, minimizing error


    #now register the appropriate random number generators for each unique bound limit
    unique_bounds_str=[]
    for bound in bounds:
        unique_bounds_str.append("%s;%s"%(bound[0],bound[1]))
    unique_bounds_str=np.unique(unique_bounds_str)
    #print("unique_bounds_str", unique_bounds_str)
    for i in range(len(unique_bounds_str)):
        minv,maxv=list(map(float,unique_bounds_str[i].split(";")))
        toolbox.register("randuni_%d"%i, np.random.uniform, minv, maxv) # create an operator that returns a random number between min and max
    

    creator.create("Individual", list, fitness=creator.FitnessMin)
    list_rand=[]
    for p in range(len(bounds)):
        bound=bounds[p]
        bounds_str="%s;%s"%(bound[0],bound[1])
        idx=np.where(unique_bounds_str==bounds_str)[0][0]
        name_rand="toolbox.randuni_%d"%idx
        list_rand.append(eval(name_rand))

    toolbox.register("individualCreator", tools.initCycle, creator.Individual,tuple(list_rand),n=1)
    #toolbox.register("individualCreator", tools.initRepeat, creator.Individual, toolbox.randuni_1, NPARS)
    toolbox.register("populationCreator", tools.initRepeat, list, toolbox.individualCreator)# create the population operator to generate a list of individuals:
    if not cxbin:
        toolbox.register("mate", tools.cxTwoPoint)
    else:
        toolbox.register("mate", tools.cxSimulatedBinary,eta=etacxbin)

    toolbox.decorate("mate", checkBounds(1))

    #if genetic:
    toolbox.register("select", tools.selTournament, tournsize=TOURNSIZE)# Tournament selection with tournament size of 3:
        
    #mutation
    #make the mutation decrease over time, both reducing sigma and the mutation probability
    #from here: https://stackoverflow.com/questions/58990269/deap-make-mutation-probability-depend-on-generation-number
    #toolbox.register("mutate", tools.mutGaussian, mu=0, sigma=CallbackProxy(lambda: max(0.5,MUTSIGMA*(1-(0.1)*(N_GEN//N_GEN_DECAY)))),indpb=CallbackProxy(lambda: max(1/NPARS,INDPB*(1-(0.1)*(N_GEN//N_GEN_DECAY)))))
    toolbox.register("mutate", tools.mutGaussian, mu=0, sigma=MUTSIGMA,indpb=INDPB)
    toolbox.decorate("mutate", checkBounds(1))

    tops=[]

    def error(pars):
        return fitnessfunc(pars)[0]

    for seed in seeds: #check how different seeds produce equally good results but with different parameter setsalgorithm
        print("seed", seed)
        sys.stdout.flush()
        random.seed(seed)
        np.random.seed(seed)
        population = toolbox.populationCreator(n=POPULATION_SIZE)

        # prepare the statistics object:
        stats = tools.Statistics(lambda ind: ind.fitness.values)
        stats.register("min", np.min)
        stats.register("avg", np.mean)

        # perform the Genetic Algorithm flow:
        hof = tools.HallOfFame(HALL_OF_FAME_SIZE)
        
        
        population, logbook = algorithms.eaSimple(population, toolbox, cxpb=P_CROSSOVER, mutpb=P_MUTATION, ngen=MAX_GENERATIONS,
                                   stats=stats, verbose=False, halloffame=hof)
            
        
        # Evolutionary Algorithm is done - extract statistics:
        minFitnessValues, meanFitnessValues = logbook.select("min", "avg")
        print("Initial fitness values:", minFitnessValues[0:10])
        print("Final fitness values:", minFitnessValues[-10:])

        if plot_fitness_evo:
            # plot statistics:
            fig,ax=plt.subplots(1,1,figsize=(3,2))

            ax.plot(minFitnessValues, color='red')
            ax.plot(meanFitnessValues, color='green')
            ax.set_xlabel('Generation')
            ax.set_ylabel('Min / Average Fitness')
            ax.set_title('Min and Average Fitness over Generations')
            plt.tight_layout()
            plt.show()
        
        #look at bests individuals and further refine -- we can just look at the hall of fame
        #fitness_list=[float(ind.fitness.values[0]) for ind in population]
        #argsort=np.argsort(fitness_list)
        #top5=argsort[0:5]
        
        for ind in hof.items:
            ar=np.asarray(ind)
            fitness=fitnessfunc(ar)[0]
            tops.append([fitness,ar,seed, "hof"])
            print("HOF ITEM")
            #print(",".join(list(map(str,parsetnames))))
            print(fitness)
            print(",".join(list(map(str,ar))))
            
            if plotintermediates:
                plotbestfunc(ar)

            out_min=minimize(error,ar,method="L-BFGS-B",bounds=bounds)
            refinedpars_out=out_min.x
            if plotintermediates:
                plotbestfunc(refinedpars_out)
            fitness=out_min.fun
            tops.append([fitness,refinedpars_out,seed,"refined"])
    
    argsort=np.argsort([x[0] for x in tops])
    best=tops[argsort[0]]
    if printbest:
        print("best parameter set")
        print("fitness", best[0], "seed", best[2])
        ar=best[1]
        print(",".join(list(map(str,ar))))
    if plotbest:
        plotbestfunc(ar)

    return best

def dataframe_from_bestpars(ar,inputs_outputs=None,fifunctions=None,logfcfunction=None,idx1=1,idx2=1,idx3=1,idxs_conditions=None,S_max=1,rates_affected=None,**kwargs):
    global_occupancy_pars=ar[0:idx1] #note that now the TF concentration is for each condition, because conditions correspond to celltypes
    globalcyclepars=ar[idx1:idx2]
    globalTFcyclepars=ar[idx2:idx3]
    dfs=[]
    for c,data_for_condition in enumerate(inputs_outputs):#contains the list of data for each number of repeats for that condition
        if idxs_conditions:
            TFconc=ar[idxs_conditions[c]:idxs_conditions[c+1]] #this is the TF concentration
            occupancy_pars=np.concatenate((global_occupancy_pars,TFconc))
        else:
            occupancy_pars=global_occupancy_pars
        TFcyclepars=globalTFcyclepars
        data_andfit_info=[]
        for nr_dataset in data_for_condition: #for each number of sites
            input_, output_, ip, condition=nr_dataset
            orientation, spacer, nrepeats, celltype=condition
            fifunction=fifunctions[nrepeats]
            npoints=len(input_)
            #outputs_r=[]
            for i in range(npoints):
                fi=fifunction(pars=occupancy_pars,S_i=input_[i],S_max=S_max,coop=False,output="avbinding") #returns average number of bound molecules on DNA
                output=logfcfunction(globalpars=globalcyclepars,TFpars=TFcyclepars,avbinding=fi,rates_affected=rates_affected)
                #outputs_r.append(output)
                input_i_withnan=np.zeros(6)
                input_i_withnan[:]=np.NaN
                input_i_withnan[0:nrepeats]=input_[i]
                points=np.zeros(10)
                points[0]=nrepeats
                points[1]=ip[i]
                points[2:2+6]=input_i_withnan
                points[-2]=output_[i]
                points[-1]=output
                data_andfit_info.append(list(points))
        df_data_and_model=pd.DataFrame(data=np.array(data_andfit_info),columns=["nrepeats","afcat","affinity_site1","affinity_site2","affinity_site3","affinity_site4","affinity_site5","affinity_site6","meandata","model"])
        df_data_and_model["sumaf"]=np.nansum(df_data_and_model.values[:,2:8],axis=1)
        dfs.append(df_data_and_model)
    return dfs
