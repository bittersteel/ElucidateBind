%% Solve combined LP using PWM scores and MinSeq hits

clear; close all; clc;

%% Input hitdata and scoremat for true and false peaks
ippeak_desc='5000TLpeaks_sttpeak0';    
load(strcat('hitdatawithPWM_',ippeak_desc,'.mat'));  
nzpwminds=find(sum(scoremat_t,1)>0); % Retain only nonzero PWMs
pwmtable=pwmtable(nzpwminds,:);
pwmlen=pwmlen(nzpwminds);
num_pwms=length(nzpwminds);
nsam=20; % Number of FPR cutoff features per PWM
num_mciters=100;
scoremat_t=scoremat_t(:,nzpwminds);
scoremat_r=scoremat_r(:,nzpwminds);
pwmpos_t=pwmpos_t(:,nzpwminds);
% pwmpos_r=pwmpos_r(:,nzpwminds);

clear nzpwminds;

%% Sort by AUROC to select only the top TFs

tprvec_allpwms=zeros(nsam,num_pwms);
fprvec_allpwms=zeros(nsam,num_pwms);
auroc=zeros(1,num_pwms);
cbase=4;

for t=1:num_pwms % For each chosen TF
    a=log(max(scoremat_r(:,t)))/log(cbase);
    b=log(min(scoremat_r(:,t)))/log(cbase);
%     b=log(min(sf((sf(:,j)>0),j)))/log(cbase);
    svec=[cbase.^(linspace(a,b,nsam-1)),0];
    
    ttemp=(scoremat_t(:,t)>=svec);
    ftemp=(scoremat_r(:,t)>=svec);
    
    tprvec_allpwms(:,t)=(sum(ttemp,1)/num_truepeaks)';
    fprvec_allpwms(:,t)=(sum(ftemp,1)/num_randpeaks)';
    auroc(1,t)=trapz(fprvec_allpwms(:,t),tprvec_allpwms(:,t));    
    
end

auroc=auroc';     
[auroc,sinds]=sort(auroc,'descend');
tprvec_allpwms=tprvec_allpwms(:,sinds);
fprvec_allpwms=fprvec_allpwms(:,sinds);
pwmtable=[pwmtable(sinds,:),table(auroc)];
pwmlen=pwmlen(sinds);
pwmpos_t=pwmpos_t(:,sinds);
% pwmpos_r=pwmpos_r(:,sinds);
scoremat_t=scoremat_t(:,sinds);
scoremat_r=scoremat_r(:,sinds);

clear ttemp ftemp;

%% Generate binary PWM submatrices for LP

ftratio=2;
num_tptrain_LP=num_truepeaks;
num_fptrain_LP=ceil(ftratio*num_tptrain_LP);
num_fptest_LP=num_randpeaks-num_fptrain_LP;

tptrain_LP_inds=1:num_tptrain_LP;
fptrain_LP_inds=1:num_fptrain_LP;
fptest_LP_inds=(num_fptrain_LP+1):num_randpeaks;

scoremat_tptrain_LP=scoremat_t(tptrain_LP_inds,:);
scoremat_fptrain_LP=scoremat_r(fptrain_LP_inds,:);
scoremat_fptest_LP=scoremat_r(fptest_LP_inds,:);

findmat_tptrain_LP=findmatfull(tptrain_LP_inds,:);
findmat_fptrain_LP=findmatrand(fptrain_LP_inds,:);
findmat_fptest_LP=findmatrand(fptest_LP_inds,:);

num_top_TFs=0; % Number of top (by AUROC) TFs to consider in LP
num_pwmfeatures=num_top_TFs*nsam;

pwm_tptrain_LP=sparse(num_tptrain_LP,num_pwmfeatures);
pwm_fptrain_LP=sparse(num_fptrain_LP,num_pwmfeatures);
pwm_fptest_LP=sparse(num_fptest_LP,num_pwmfeatures);

pwmtable_top_TFs=pwmtable(1:num_top_TFs,:);
tfname=cell(num_pwmfeatures,1);
tpr=zeros(num_pwmfeatures,1);
fpr=zeros(num_pwmfeatures,1);

for t=1:num_top_TFs
    a=log(max(scoremat_r(:,t)))/log(cbase);
    b=log(min(scoremat_r(:,t)))/log(cbase);
%     b=log(min(sf((sf(:,j)>0),j)))/log(cbase);
    svec=[cbase.^(linspace(a,b,nsam-1)),0];

    colstt_ind=nsam*(t-1)+1;
    colstp_ind=colstt_ind+nsam-1;
    tfname(colstt_ind:colstp_ind)=pwmtable_top_TFs.HGNC_symbol(t);
    tpr(colstt_ind:colstp_ind)=tprvec_allpwms(:,t);
    fpr(colstt_ind:colstp_ind)=fprvec_allpwms(:,t);
    
    pwm_tptrain_LP(:,colstt_ind:colstp_ind)=(scoremat_tptrain_LP(:,t)>=svec);
    pwm_fptrain_LP(:,colstt_ind:colstp_ind)=(scoremat_fptrain_LP(:,t)>=svec);
    pwm_fptest_LP(:,colstt_ind:colstp_ind)=(scoremat_fptest_LP(:,t)>=svec);
end

pwmfeatures=table(tfname,tpr,fpr);
clear tfname tpr fpr colstt_ind colstp_ind a b svec;

%% Solve the LP : maxsumtpr

uu=3; % Upper bound on r

minprob_disctruepeak=0; ttp=-1*log10(1-minprob_disctruepeak); % Not utilized
maxprob_discfalsepeak=0.1; ffp=-1*log10(1-maxprob_discfalsepeak);
Nparam=Inf; tprfprspec='fprpoint1_maxsumtpr_ncapInf'; rcap=uu*Nparam; % Unbounded sum of r
% Nparam=10000; tprfprspec=strcat('fprpoint1_maxsumtpr_ncap',num2str(Nparam)); rcap=uu*Nparam; % Bounded sum of r
maxdisc_falsepeaks=ones(num_fptrain_LP,1); mindisc_truepeaks=zeros(num_tptrain_LP,1); 

%% MinSeqs+PWM feature model

num_features=maxnumminseqs+num_pwmfeatures;
feature_wts=zeros(num_features,1); reg_factor=1;
A_tptrain_LP=[findmat_tptrain_LP,pwm_tptrain_LP]; A_tptrain_LP(A_tptrain_LP>0)=1;
A_fptrain_LP=[findmat_fptrain_LP,pwm_fptrain_LP]; A_fptrain_LP(A_fptrain_LP>0)=1;
A_fptest_LP=[findmat_fptest_LP,pwm_fptest_LP]; A_fptest_LP(A_fptest_LP>0)=1;

%% MinSeq features only model

% num_features=maxnumminseqs;
% feature_wts=zeros(num_features,1); reg_factor=1;
% A_tptrain_LP=findmat_tptrain_LP; A_tptrain_LP(A_tptrain_LP>0)=1;
% A_fptrain_LP=findmat_fptrain_LP; A_fptrain_LP(A_fptrain_LP>0)=1;
% A_fptest_LP=findmat_fptest_LP; A_fptest_LP(A_fptest_LP>0)=1;

%% Solve LP

% % Case with bound on rcap 
% LP.b=[zeros(num_tptrain_LP,1); ffp*ones(num_fptrain_LP,1); rcap];
% LP.f=[feature_wts; -1*reg_factor*ones(num_tptrain_LP,1)];
% LP.A=[-1*A_tptrain_LP,eye(num_tptrain_LP);...
%     A_fptrain_LP,zeros(num_fptrain_LP,num_tptrain_LP);
%     ones(1,num_features),zeros(1,num_tptrain_LP);];

% Case with rcap = Inf
LP.b=[zeros(num_tptrain_LP,1); ffp*ones(num_fptrain_LP,1); ];
LP.f=[feature_wts; -1*reg_factor*ones(num_tptrain_LP,1)];
LP.A=[-1*A_tptrain_LP,eye(num_tptrain_LP);...
    A_fptrain_LP,zeros(num_fptrain_LP,num_tptrain_LP);];

LP.lb=zeros(size(LP.A,2),1);
LP.ub=uu*ones(size(LP.A,2),1);
LP.options = optimoptions('linprog','Display','iter','ConstraintTolerance',1e-4,...
    'Algorithm','dual-simplex','MaxTime',200000,'Diagnostics','on');

tic % Start LP timer
[soln_r, soln_fval, soln_exitflag, soln_output, soln_lambda]=...
    linprog(LP.f,LP.A,LP.b,[],[],LP.lb,LP.ub,LP.options);
toc % Stop LP timer

soln_r(soln_r<0)=0; soln_r(soln_r>uu)=uu; % Get rid of erratic values (slightly below 0 or above uu)
r=soln_r(1:num_features);
alpha=soln_r(num_features+1:end);
z=1-(10.^(-1*r)); % "z-score of each feature" component of solution
mindisc_truepeaks=1-(10.^(-1*alpha)); % "Max bound parameter" component of solution
bveclp=LP.b;

ess_top_TFs_inds=unique(ceil(find(z(end-(num_pwmfeatures-1):end))/nsam)); % empty when num_pwmfeatures=0
ess_top_TFs=pwmtable_top_TFs(ess_top_TFs_inds,:);


%% Empirical TPR and FPR

h=zeros(num_features,num_mciters);
tpr_mc=zeros(num_mciters,1);
fpr_mc=zeros(num_mciters,1);
for k=1:num_mciters
    for j=1:num_features
        x=rand;
        if x<z(j)
            h(j,k)=1;
        end
    end
    Atrue_cur=A_tptrain_LP(:,find(h(:,k)));
    tpr_mc(k)=length(find(sum(Atrue_cur,2)))/num_tptrain_LP;    
    Atest_cur=A_fptest_LP(:,find(h(:,k))); 
    fpr_mc(k)=length(find(sum(Atest_cur,2)))/num_fptest_LP;    
end

mean_tpr_mc=mean(tpr_mc);
mean_fpr_mc=mean(fpr_mc);
stddev_tpr_mc=std(tpr_mc);
stddev_fpr_mc=std(fpr_mc);
relstddev_tpr_mc=stddev_tpr_mc./mean_tpr_mc;
relstddev_fpr_mc=stddev_fpr_mc./mean_fpr_mc;

%% Theoretical TPR and FPR

pvectrue=zeros(num_tptrain_LP,1);
pvecftrain=zeros(num_fptrain_LP,1);
pvecftest=zeros(num_fptest_LP,1);
zcur=1-z;

for i=1:num_tptrain_LP
    ff=find(A_tptrain_LP(i,:));
    if ~isempty(ff)
        pvectrue(i)=1-prod(zcur(ff));
    end
end

for i=1:num_fptrain_LP
    ff=find(A_fptrain_LP(i,:));
    if ~isempty(ff)
        pvecftrain(i)=1-prod(zcur(ff));
    end
end

for i=1:num_fptest_LP
    ff=find(A_fptest_LP(i,:));
    if ~isempty(ff)
        pvecftest(i)=1-prod(zcur(ff));
    end
end

tpr_th=sum(pvectrue)/length(pvectrue);
fpr_th=sum(pvecftest)/length(pvecftest);

easytable=[tpr_th,mean_tpr_mc,fpr_th,mean_fpr_mc,stddev_tpr_mc,...
    stddev_fpr_mc,relstddev_tpr_mc,relstddev_fpr_mc];

% Excluded 'findmatfull','findmatrand','LP'
save(strcat('LPminseqsoln_',ippeak_desc,'_ftr',num2str(ftratio),'_',num2str(num_top_TFs),'TFs_',tprfprspec,'.mat'),...
    'minseq','num_pwms','maxnumminseqs','truepeaks','num_truepeaks','randpeaks','num_randpeaks','pwmtable','nsam',...
    'pwmlen','pwmpos_t','tprvec_allpwms','fprvec_allpwms','num_top_TFs','num_pwmfeatures','ftratio','pwmfeatures',...
    'num_features','num_tptrain_LP','num_fptrain_LP','num_fptest_LP','tptrain_LP_inds','fptrain_LP_inds','fptest_LP_inds',...
    'scoremat_tptrain_LP','scoremat_fptrain_LP','scoremat_fptest_LP','A_tptrain_LP','A_fptrain_LP','A_fptest_LP',...
    'minprob_disctruepeak','maxprob_discfalsepeak','Nparam','uu','rcap','bveclp','r','alpha','z','maxdisc_falsepeaks',...
    'mindisc_truepeaks','pwmtable_top_TFs','ess_top_TFs','num_mciters','pvectrue','pvecftrain','pvecftest','easytable');



