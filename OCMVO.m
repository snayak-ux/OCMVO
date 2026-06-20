function out=OCMVO(problem,params)
global fixedimg transformedimg
CostFunction =problem.CostFunction;




N=50;
dim=problem.nVar;



TEST_RUN=10;
fes=zeros(TEST_RUN,1);%initialize fes by zeros 
best_it=zeros(TEST_RUN,1);%best iteration is a matrix where we store the best result

FES=5000;

Max_time=round(FES/N);

lb=[problem.TxMin problem.TyMin problem.RotMin]; %where mini is the lower bound of variable n
ub=[problem.TxMax problem.TyMax problem.RotMax]; %where maxi is the upper bound of variable n



tic;
for test=1:1:TEST_RUN

rand('twister', sum(100*clock));



%Two variables for saving the position and inflation rate (fitness) of the best universe
Best_universe=zeros(1,dim);
Best_universe_Inflation_rate=inf;

%Initialize the positions of universes
%Universes=initialization(N,dim,ub,lb);
k=1;
p=4;
ch(1)=0.7;
for i=1:1:N
    for j=1:1:dim
      Universes(i,j)=lb(j)+(ub(j)-lb(j)).*ch(k);
      ch(k+1)=p*ch(k)*(1-ch(k));
      k=k+1;
    end  
end
%Minimum and maximum of Wormhole Existence Probability (min and max in
% Eq.(3.3) in the paper
WEP_Max=1;
WEP_Min=0.2;

Convergence_curve=zeros(1,Max_time);

%Iteration(time) counter
Time=1;

Inflation_rates=zeros(1,N);
fitcount=0;
for i=1:1:N
    Inflation_rates(1,i)=CostFunction(Universes(i,:));
    fitcount=fitcount+1;
    
end




dynXmin=min(Universes);
dynXmax=max(Universes);

centroid=mean(Universes);


for i=1:1:N
    
    Opp_Universes(i,:)=2*centroid-Universes(i,:);
    for j=1:1:dim
        
        if Opp_Universes(i,j) > dynXmax(j) 
             
          d=centroid(j);
          c=dynXmax(j);
          Opp_Universes(i,j)=d+(c-d).*rand;
        end
        
        if Opp_Universes(i,j) < dynXmin(j) 
             
          d=dynXmin(j);
          c=centroid(j);
          Opp_Universes(i,j)=d+(c-d).*rand;
        end
        
     end
    Opp_Inflation_rates(1,i)=CostFunction(Opp_Universes(i,:));
    fitcount=fitcount+1;
end

   
   AllFitness=[ Inflation_rates Opp_Inflation_rates];
   All_X=[Universes;  Opp_Universes];
   
   [sorted_fitness index]=sort(AllFitness);
   Universes=All_X(index(1:N),:);
   Inflation_rates=sorted_fitness(1:N);
   
    Best_universe_Inflation_rate=Inflation_rates(1,1);
    Best_universe=Universes(1,:);


   
Pgj(1)=0.3;

eta=1.0;
mu=1;
sigma=0.25;


while fitcount < FES  
    
    %Eq. (3.3) in the paper
    WEP=WEP_Min+Time*((WEP_Max-WEP_Min)/Max_time);
    
    %Travelling Distance Rate (Formula): Eq. (3.4) in the paper
    %p=6;
    p=1+9*(Time/Max_time);
    TDR=1-((Time)^(1/p)/(Max_time)^(1/p));
    
    %Inflation rates (I) (fitness values)
    %Inflation_rates=zeros(1,size(Universes,1));
    
    %-----Generation Jumping--------------------------
    if Time >1
       Pgj(Time)=Pgj(Time-1)*normrnd(mu,sigma);
    end
    
    if mod(Time,50)==0
        beta=0.01+(0.9-0.01).*rand;
        eta=beta*eta;
        
    end
    
    
    
    if rand < Pgj(Time)
      
     dynXmin=min(Universes);
     dynXmax=max(Universes);
     
     centroid=mean(Universes);
     %cauchy_rand=tan((rand(1,dim)-0.5).*pi);
     %alpha=1-eta.*cauchy_rand;

    for i=1:1:N
    
        Opp_Universes(i,:)=2.*centroid-Universes(i,:);
    for j=1:1:dim
        
        if  Opp_Universes(i,j) > dynXmax(j) 
             
          d=centroid(j);
          c=dynXmax(j);
          Opp_Universes(i,j)=d+(c-d).*rand;
        end
        
        if Opp_Universes(i,j) < dynXmin(j) 
             
          d=dynXmin(j);
          c=centroid(j);
          Opp_Universes(i,j)=d+(c-d).*rand;
        end
        
        
        
    end
        Opp_Inflation_rates(1,i)=CostFunction(Opp_Universes(i,:));
        fitcount=fitcount+1;
        
    end

   
   AllFitness=[ Inflation_rates Opp_Inflation_rates];
   All_X=[Universes;  Opp_Universes];
   
   [sorted_fitness index]=sort(AllFitness);
   Universes=All_X(index(1:N),:);
   Inflation_rates=sorted_fitness(1:N);
   
   Best_universe_Inflation_rate=Inflation_rates(1,1);
   Best_universe=Universes(1,:);   
        
    else    
    
    
    for i=1:size(Universes,1)
        
        %Boundary checking (to bring back the universes inside search
        % space if they go beyoud the boundaries
        Flag4ub=Universes(i,:)>ub;
        Flag4lb=Universes(i,:)<lb;
        Universes(i,:)=(Universes(i,:).*(~(Flag4ub+Flag4lb)))+ub.*Flag4ub+lb.*Flag4lb;
        
        %Calculate the inflation rate (fitness) of universes
        Inflation_rates(1,i)=CostFunction(Universes(i,:));
        fitcount=fitcount+1;
        %Elitism
        if Inflation_rates(1,i)<Best_universe_Inflation_rate
            Best_universe_Inflation_rate=Inflation_rates(1,i);
            Best_universe=Universes(i,:);
        end
        
    end
    
    [sorted_Inflation_rates,sorted_indexes]=sort(Inflation_rates);
    
    for newindex=1:N
        Sorted_universes(newindex,:)=Universes(sorted_indexes(newindex),:);
    end
    
    %Normaized inflation rates (NI in Eq. (3.1) in the paper)
    normalized_sorted_Inflation_rates=normr(sorted_Inflation_rates);
    
    Universes(1,:)= Sorted_universes(1,:);
    
    %Update the Position of universes
    for i=2:size(Universes,1)%Starting from 2 since the firt one is the elite
        Back_hole_index=i;
        for j=1:size(Universes,2)
            r1=rand();
            if r1<normalized_sorted_Inflation_rates(i)
                White_hole_index=RouletteWheelSelection(-sorted_Inflation_rates);% for maximization problem -sorted_Inflation_rates should be written as sorted_Inflation_rates
                if White_hole_index==-1
                    White_hole_index=1;
                end
                %Eq. (3.1) in the paper
                Universes(Back_hole_index,j)=Sorted_universes(White_hole_index,j);
            end
            
            if (size(lb',1)==1)
                %Eq. (3.2) in the paper if the boundaries are all the same
                r2=rand();
                if r2<WEP
                    r3=rand();
                    if r3<0.5
                        Universes(i,j)=Best_universe(1,j)+TDR*((ub-lb)*rand+lb);
                    end
                    if r3>0.5
                        Universes(i,j)=Best_universe(1,j)-TDR*((ub-lb)*rand+lb);
                    end
                end
            end
            
            if (size(lb',1)~=1)
                %Eq. (3.2) in the paper if the upper and lower bounds are
                %different for each variables
                r2=rand();
                if r2<WEP
                    r3=rand();
                    if r3<0.5
                        Universes(i,j)=Best_universe(1,j)+TDR*((ub(j)-lb(j))*rand+lb(j));
                    end
                    if r3>0.5
                        Universes(i,j)=Best_universe(1,j)-TDR*((ub(j)-lb(j))*rand+lb(j));
                    end
                end
            end
            
        end
    end
    
    end
    
    
    %-------------mutation
%     cauchy_rand=tan((rand(1,dim)-0.5).*pi);
%     mut_Best_universe=Best_universe+(ub-lb).*cauchy_rand;
%     mut_Inflation_rates=feval( fhd, mut_Best_universe',func_num);
%     fitcount=fitcount+1;
%     if mut_Inflation_rates < Best_universe_Inflation_rate
%        Best_universe_Inflation_rate=mut_Inflation_rates ;
%        Best_universe=mut_Best_universe;
%     end
    
    %Update the convergence curve
    Convergence_curve(Time)=Best_universe_Inflation_rate;
    
%     if Time>2
%         line([Time-1 Time], [Convergence_curve(Time-1) Convergence_curve(Time)],'Color','b')
%         xlabel('Iteration');
%         ylabel('Best score obtained so far');        
%         drawnow
%     end
%  
%     
%     set(handles.itertext,'String', ['The current iteration is ', num2str(Time)])
%     set(handles.optimumtext,'String', ['The current optimal value is ', num2str(Best_universe_Inflation_rate)])
%     
    Time=Time+1;
    
    
    %err=abs(extremum(func_num) - Best_universe_Inflation_rate);
    
    
end

fprintf('global best=%f\n',Best_universe_Inflation_rate);
 
% best_it(test,1)=err;
 
 
 %fprintf('RUN %d is completed=================\n',test);
 
 fes(test,1)=fitcount;
end

%cpu_time=toc;
%T2=cpu_time/TEST_RUN

%best_run=min( best_it)
%worst_run=max( best_it )
%mean_run=mean( best_it)
%median_run=median(best_it);
%std_run=std( best_it)

%mean_fes=mean(fes)
%std_fes=std(fes)

%Succes_Ratio=(sum(best_it < 10e-8)/TEST_RUN)*100;
%filename='MVO_OBL.xlsx';
%sheet=sprintf('%dD',dim);
%if func_num>=26
    %column=sprintf('A%c','A'+func_num-26);
%else
     %column=sprintf('%c','A'+func_num);
%end

%range=sprintf('%s2:%s51',column,column);

%xlswrite(filename,  best_it, sheet, range);
%xlswrite(filename,  best_it, sheet, range);

%range=sprintf('%s53',column);
%xlswrite(filename, best_run, sheet, range);

%range=sprintf('%s54',column);
%xlswrite(filename, worst_run, sheet, range);

%range=sprintf('%s55',column);
%xlswrite(filename, median_run, sheet, range);

%range=sprintf('%s56',column);
%xlswrite(filename, mean_run, sheet, range);

%range=sprintf('%s57',column);
%xlswrite(filename, std_run, sheet, range);

%range=sprintf('%s58',column);
%xlswrite(filename, mean_fes, sheet, range);

%range=sprintf('%s59',column);
%xlswrite(filename, std_fes, sheet, range);

%range=sprintf('%s61',column);
%xlswrite(filename, Succes_Ratio, sheet, range);

out.BestSol=Best_universe;
out.BestCost=Best_universe_Inflation_rate;
image_transformation(out.BestSol);

%imtool(transformedimg)
%out.BestPcc=pcc(fixedimg,transformedimg);
end%func


