%% Get performance of single PWMs on either remaining or all peaks

clear; close all; clc;

%% Get binary matrices

cbase=4;
% rnatable=readtable('pwm_with_RNAseq.xlsx','Sheet','Sheet1');
ip_desc='5000TLpeaks_sttpeak0';
ip_file=strcat('LPminseqsoln_',ip_desc,'_ftr2_0TFs_fprpoint1_maxsumtpr_ncapInf.mat');
load(ip_file,'pvectrue','pvecftrain','pvecftest','A_tptrain_LP','A_fptrain_LP','A_fptest_LP','truepeaks',...
    'maxnumminseqs','minseq');
pvecthr=0.9;
num_mciters=100;
z_ess_thr=0.001;

directpeakinds=find(pvectrue>=pvecthr); % PWM discovery on remaining peaks after MinSeq discovery

A_tptrain_leftLP=A_tptrain_LP(directpeakinds,:); 
A_tptrain_leftLP(A_tptrain_leftLP>0)=1;
A_fptrain_leftLP=A_fptrain_LP; 
A_fptrain_leftLP(A_fptrain_leftLP>0)=1;
A_fptest_leftLP=A_fptest_LP; 
A_fptest_leftLP(A_fptest_leftLP>0)=1;
num_tptrain_leftLP=size(A_tptrain_leftLP,1);
num_fptrain_leftLP=size(A_fptrain_leftLP,1);
num_fptest_leftLP=size(A_fptest_leftLP,1);

clear A_tptrain_LP A_fptrain_LP A_fptest_LP;

%% Solve the LP : maxsumtpr

ur=3; % Upper bound on r
ubeta=3;

num_directfeatures=maxnumminseqs;
minprob_disctruepeak=pvecthr; ttp=-1*log10(1-minprob_disctruepeak); % Not utilized
maxprob_discfalsepeak=0.1; ffp=-1*log10(1-maxprob_discfalsepeak);
feature_wts=[ones(num_directfeatures,1); zeros(num_fptrain_leftLP,1)]; 
% feature_wts=[1./minseq.bi; zeros(num_fptrain_leftLP,1)]; % Weight by 1/BI

sigmabetabound=ffp*num_fptrain_leftLP; % Strict case
% sigmabetabound=ur*maxprob_discfalsepeak*num_fptrain_leftLP; % Moderate case
% sigmabetabound=(ur+1)*num_fptrain_leftLP; % Infinity case: test case

% Case with rcap = Inf
LP.b=[-1*ttp*ones(num_tptrain_leftLP,1); zeros(num_fptrain_leftLP,1); sigmabetabound]; 
LP.f=feature_wts;
LP.A=[-1*A_tptrain_leftLP, zeros(num_tptrain_leftLP,num_fptrain_leftLP);...
    A_fptrain_leftLP, -1*eye(num_fptrain_leftLP);...
    zeros(1,num_directfeatures),ones(1,num_fptrain_leftLP)];
%     zeros(1,num_bandfeatures),zeros(1,num_tptrain_2LP),ones(1,num_fptrain_2LP)];

LP.lb=zeros(size(LP.A,2),1);
LP.ub=[ur*ones(num_directfeatures,1); ubeta*ones(num_fptrain_leftLP,1)];
LP.options = optimoptions('linprog','Display','iter','ConstraintTolerance',1e-5,'Algorithm','interior-point',...
    'MaxIterations',200000,'Diagnostics','on');

tic % Start LP timer
[soln_r, soln_fval, soln_exitflag, soln_output, soln_lambda]=...
    linprog(LP.f,LP.A,LP.b,[],[],LP.lb,LP.ub,LP.options);
toc % Stop LP timer

soln_r(soln_r<0)=0; soln_r(soln_r>ur)=ur; % Get rid of erratic values (slightly below 0 or above ur)

r_dir=soln_r(1:num_directfeatures);
beta_dir=soln_r(num_directfeatures+1:end);
z_dir=1-(10.^(-1*r_dir)); % "z-score of each feature" component of solution
maxdisc_falsepeaks=1-(10.^(-1*beta_dir));
num_ess_features=length(find(z_dir>z_ess_thr));

%% Empirical TPR and FPR

h=zeros(num_directfeatures,num_mciters);
tpr_mc=zeros(num_mciters,1);
fpr_mc=zeros(num_mciters,1);
for k=1:num_mciters
    for j=1:num_directfeatures
        x=rand;
        if x<z_dir(j)
            h(j,k)=1;
        end
    end
    Atrue_cur=A_tptrain_leftLP(:,find(h(:,k)));
    tpr_mc(k)=length(find(sum(Atrue_cur,2)))/num_tptrain_leftLP;    
    Atest_cur=A_fptest_leftLP(:,find(h(:,k))); 
    fpr_mc(k)=length(find(sum(Atest_cur,2)))/num_fptest_leftLP;    
end

mean_tpr_mc=mean(tpr_mc);
mean_fpr_mc=mean(fpr_mc);
stddev_tpr_mc=std(tpr_mc);
stddev_fpr_mc=std(fpr_mc);
relstddev_tpr_mc=stddev_tpr_mc./mean_tpr_mc;
relstddev_fpr_mc=stddev_fpr_mc./mean_fpr_mc;

%% Theoretical TPR and FPR

pvecdirtrue_leftLP=zeros(num_tptrain_leftLP,1);
pvecftrain_leftLP=zeros(num_fptrain_leftLP,1);
pvecftest_leftLP=zeros(num_fptest_leftLP,1);
zcur=1-z_dir;

for i=1:num_tptrain_leftLP
    ff=find(A_tptrain_leftLP(i,:));
    if ~isempty(ff)
        pvecdirtrue_leftLP(i)=1-prod(zcur(ff));
    end
end

for i=1:num_fptrain_leftLP
    ff=find(A_fptrain_leftLP(i,:));
    if ~isempty(ff)
        pvecftrain_leftLP(i)=1-prod(zcur(ff));
    end
end

for i=1:num_fptest_leftLP
    ff=find(A_fptest_leftLP(i,:));
    if ~isempty(ff)
        pvecftest_leftLP(i)=1-prod(zcur(ff));
    end
end

tpr_th=sum(pvecdirtrue_leftLP)/length(pvecdirtrue_leftLP);
fpr_th=sum(pvecftest_leftLP)/length(pvecftest_leftLP);

easytable=[tpr_th,mean_tpr_mc,fpr_th,mean_fpr_mc,stddev_tpr_mc,...
    stddev_fpr_mc,relstddev_tpr_mc,relstddev_fpr_mc];


save(strcat('directpeaks_',ip_desc,'_leftLPminseqsoln_intpoint_sumbeta.mat'),'minseq','maxnumminseqs','truepeaks','directpeakinds','num_directfeatures','feature_wts',...
    'num_tptrain_leftLP','num_fptrain_leftLP','num_fptest_leftLP','A_tptrain_leftLP','A_fptrain_leftLP','A_fptest_leftLP',...
    'minprob_disctruepeak','maxprob_discfalsepeak','ur','ubeta','r_dir','z_dir','beta_dir','z_ess_thr','maxdisc_falsepeaks',...
    'sigmabetabound','num_ess_features','num_mciters','pvecdirtrue_leftLP','pvecftrain_leftLP','pvecftest_leftLP','easytable');


