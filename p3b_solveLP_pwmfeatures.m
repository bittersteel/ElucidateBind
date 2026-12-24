%% Get performance of single PWMs on either remaining or all peaks

clear; close all; clc;

%% Get binary matrices

cbase=4;
rnatable=readtable('pwm_with_RNAseq.xlsx','Sheet','Sheet1');
ip_desc='5000TLpeaks_sttpeak0_ftr2_0TFs_fprpoint1_maxsumtpr_ncapInf';
ip_file=strcat('LPminseqsoln_',ip_desc,'.mat');
load(ip_file);
nsam=60; % Number of sample points per TF
rna_thr=5; % 1.5 for K562, 1 for IMR90, 0.3 for 697
pvecthr=0.9;

%% RNA thresholding

rnavals=zeros(height(pwmtable),2);
for gg=1:height(pwmtable)
    
    %         tgg=pwmtable.Ensembl_ID{gg};
    %         gginds=find(contains(rnatable.gene_id,tgg));
    tgg=strcat(char(39),pwmtable.HGNC_symbol{gg},char(39));
    gginds=find(strcmp(rnatable.gname,tgg));
    
    if ~isempty(gginds)
        gginds=gginds(1);
        rnavals(gg,:)=table2array(rnatable(gginds,4:5)); % Values in col4 and col5 are TPM and FPKM respectively
    end
end
seltf_inds=find(rnavals(:,2)>=rna_thr);
pwmtable_sel_TFs=pwmtable(seltf_inds,:);  pwmlen=pwmlen(seltf_inds,:); pwmpos_t=pwmpos_t(:,seltf_inds);
num_sel_TFs=height(pwmtable_sel_TFs);
tprvec_allpwms=tprvec_allpwms(:,seltf_inds); fprvec_allpwms=fprvec_allpwms(:,seltf_inds);
scoremat_tptrain_LP=scoremat_tptrain_LP(:,seltf_inds);
scoremat_fptrain_LP=scoremat_fptrain_LP(:,seltf_inds);
scoremat_fptest_LP=scoremat_fptest_LP(:,seltf_inds);
rna_tpm=rnavals(seltf_inds,1);
rna_fpkm=rnavals(seltf_inds,2);
seltfno=(1:num_sel_TFs)';
pwmtable_sel_TFs=[table(seltfno),pwmtable_sel_TFs,table(rna_fpkm,rna_tpm)];

%% Continue regular procedure

rempeakinds=find(pvectrue<pvecthr); % PWM discovery on remaining peaks after MinSeq discovery
%     rempeakinds=1:length(pvectrue); % PWM discovery on all peaks
pwmpos_rem=pwmpos_t(rempeakinds,:);
smt=scoremat_tptrain_LP(rempeakinds,:);
num_remtptrain=size(smt,1); 
num_tptrain=size(scoremat_tptrain_LP,1);
num_fptrain=size(scoremat_fptrain_LP,1); 
num_fptest=size(scoremat_fptest_LP,1);

grpeakflagvec=ones(num_tptrain,1);  
grpeakflagvec(rempeakinds)=0; % Identify 'non-GR' peaks

num_pwmfeatures=num_sel_TFs*nsam;
tfname=cell(num_pwmfeatures,1);
bsmremtptrain=sparse(num_remtptrain,num_pwmfeatures);
bsmtptrain=sparse(num_tptrain,num_pwmfeatures);
bsmfptrain=sparse(num_fptrain,num_pwmfeatures);
bsmfptest=sparse(num_fptest,num_pwmfeatures);
tprsing=zeros(num_pwmfeatures,1);
fprsing=zeros(num_pwmfeatures,1);
tpsfound=zeros(num_pwmfeatures,1);
rfpkm=zeros(num_pwmfeatures,1);
rtpm=zeros(num_pwmfeatures,1);
tfno=zeros(num_pwmfeatures,1);
auroc_rnathr_rem=zeros(num_sel_TFs,1);

for t=1:num_sel_TFs
    a=log(max(scoremat_fptrain_LP(:,t)))/log(cbase);
    b=log(min(scoremat_fptrain_LP(:,t)))/log(cbase);
    %     b=log(min(sf((sf(:,j)>0),j)))/log(cbase);
    svec=[cbase.^(linspace(a,b,nsam-1)),0];
    
    colstt_ind=nsam*(t-1)+1;
    colstp_ind=colstt_ind+nsam-1;
    tfname(colstt_ind:colstp_ind)=pwmtable_sel_TFs.HGNC_symbol(t);
    %         tprsing(colstt_ind:colstp_ind)=tprvec_allpwms(:,t);
    %         fprsing(colstt_ind:colstp_ind)=fprvec_allpwms(:,t);
    
    bsmremtptrain(:,colstt_ind:colstp_ind)=(smt(:,t)>=svec);
    bsmtptrain(:,colstt_ind:colstp_ind)=(scoremat_tptrain_LP(:,t)>=svec);
    bsmfptrain(:,colstt_ind:colstp_ind)=(scoremat_fptrain_LP(:,t)>=svec);
    bsmfptest(:,colstt_ind:colstp_ind)=(scoremat_fptest_LP(:,t)>=svec);
    
    tpsfound(colstt_ind:colstp_ind)=sum(bsmremtptrain(:,colstt_ind:colstp_ind),1);
    tprsing(colstt_ind:colstp_ind)=tpsfound(colstt_ind:colstp_ind)/num_remtptrain;
    fprsing(colstt_ind:colstp_ind)=sum(bsmfptrain(:,colstt_ind:colstp_ind),1)/num_fptrain;
    rfpkm(colstt_ind:colstp_ind)=pwmtable_sel_TFs.rna_fpkm(t)*ones(nsam,1);
    rtpm(colstt_ind:colstp_ind)=pwmtable_sel_TFs.rna_tpm(t)*ones(nsam,1);
    tfno(colstt_ind:colstp_ind)=pwmtable_sel_TFs.seltfno(t)*ones(nsam,1);
    auroc_rnathr_rem(t)=trapz([0;fprsing(colstt_ind:colstp_ind);1],[0;tprsing(colstt_ind:colstp_ind);1]);
    disp(t);
end

featuretable=table(tfno,tfname,fprsing,tprsing,tpsfound,rfpkm,rtpm);
pwmtable_sel_TFs=[pwmtable_sel_TFs,table(auroc_rnathr_rem)];
%     tprsing=[0;tprsing;1]; fprsing=[0;fprsing;1];
%     featuretable=[{'NR3C1',0,0};featuretable;{'NR3C1',1,1}];

%% Get convex hull

tfinf=cell(height(featuretable),1);
for jj=1:height(featuretable)
    tfinf{jj}=featuretable.tfname(jj);
end

dinds=find(tprsing-fprsing>0);
tprsing_ch=[0;tprsing(dinds);1]; fprsing_ch=[0;fprsing(dinds);1]; 

ch_inds=convhull(fprsing_ch,tprsing_ch); % Convex hull indices


tprmargin=0.25; maxfprbandfeature=0.5; mintpsfound=3*ceil(num_remtptrain/100);
xp=fprsing_ch(ch_inds); 
yp=(tprsing_ch(ch_inds)-tprmargin); yp(yp<0)=0;
xp=[xp(1);1;xp(2:end)]; yp=[yp(1);0;yp(2:end)];
in_inds = inpolygon(fprsing,tprsing,xp,yp); 

band_inds=1:length(tprsing); band_inds=band_inds(~in_inds); % Points to be included (points in the band)
band_inds=intersect(intersect(band_inds,find(fprsing<=maxfprbandfeature)),find(featuretable.tpsfound>=mintpsfound));
ft_band=featuretable(band_inds,:);

noband_inds=setdiff((1:length(tprsing))',band_inds); % Points to be excluded (points outside the band)

bsmremtptrain=bsmremtptrain(:,band_inds);
bsmtptrain=bsmtptrain(:,band_inds);
bsmfptrain=bsmfptrain(:,band_inds);
bsmfptest=bsmfptest(:,band_inds);

pfig=figure; hold on; 
mksize=6; % Marker size in scatter plot
cvec=log2(featuretable.rfpkm); % Color vector
pch=plot(fprsing_ch(ch_inds),tprsing_ch(ch_inds),'k--'); % Plot the boundary

p_band=scatter(fprsing(band_inds),tprsing(band_inds),mksize+13,cvec(band_inds),'filled','o'); 
% p_band=scatter(fprsing(band_inds),tprsing(band_inds),mksize+13,'r','filled','o'); 
colormap jet; % Other options  'winter', 'summer', etc.
% tfrow_band=dataTipTextRow('TF: ',tfinf(band_inds)); % Append TF name in label
% p_band.DataTipTemplate.DataTipRows(end+1) = tfrow_band;
% fpkmrow_band=dataTipTextRow('FPKM: ',rfpkm(band_inds)); % Append FPKM in label
% p_band.DataTipTemplate.DataTipRows(end+1) = fpkmrow_band;
% set(gca,'Color','k'); % Black background

% p_noband=scatter(fprsing(noband_inds),tprsing(noband_inds),mksize,cvec(noband_inds),'filled','d'); 
p_noband=scatter(fprsing(noband_inds),tprsing(noband_inds),mksize,[200,200,200]/256,'filled','d'); 
colormap jet; % Other options  'winter', 'summer', etc.
% tfrow_noband=dataTipTextRow('TF: ',tfinf(noband_inds)); % Append TF name in label
% p_noband.DataTipTemplate.DataTipRows(end+1) = tfrow_noband;
% fpkmrow_noband=dataTipTextRow('FPKM: ',rfpkm(noband_inds)); % Append FPKM in label
% p_noband.DataTipTemplate.DataTipRows(end+1) = fpkmrow_noband;
% set(gca,'Color','k'); % Black background
colorbar;
title('Convex hull of PWMs','Interpreter','none');
xlabel('FPR'); ylabel('TPR'); hold off;

%% Solve LP with hull features

num_mciters=100;
num_tptrain_2LP=num_remtptrain;
fremratio=5;
num_fptrain_2LP=fremratio*num_tptrain_2LP; % Case where nftrain=k*nrempeaks
% num_fptrain_2LP=num_fptrain; % Case where nftrain=5000

num_fptest_2LP=num_fptest;

% num_fptrain_2LP=num_fptrain_LP;
% num_fptest_2LP=num_fptest_LP;

ur=3; % Upper bound on r
ualpha=3;
ubeta=3;

approx_maxprob_disceachfalsepeak=0.2; ffp=-1*log10(1-approx_maxprob_disceachfalsepeak);
sigmabetabound=ffp*num_fptrain_2LP; % Strict case
% sigmabetabound=ur*approx_maxprob_disceachfalsepeak*num_fptrain_2LP; % Moderate case
% sigmabetabound=(ur+1)*num_fptrain_2LP; % Infinity bound test case

%% PWM band feature model

num_bandfeatures=size(bsmremtptrain,2);
feature_wts=ones(num_bandfeatures,1); reg_factor=0.01;
A_tptrain_2LP=bsmremtptrain(1:num_tptrain_2LP,:); A_tptrain_2LP(A_tptrain_2LP>0)=1;
A_fptrain_2LP=bsmfptrain(1:num_fptrain_2LP,:); A_fptrain_2LP(A_fptrain_2LP>0)=1;
A_fptest_2LP=bsmfptest(1:num_fptest_2LP,:); A_fptest_2LP(A_fptest_2LP>0)=1;

% Case with rcap = Inf
LP.b=[zeros(num_tptrain_2LP,1); zeros(num_fptrain_2LP,1); sigmabetabound];
LP.f=[reg_factor*feature_wts; -1*ones(num_tptrain_2LP,1); zeros(num_fptrain_2LP,1)];
LP.A=[-1*A_tptrain_2LP,eye(num_tptrain_2LP),zeros(num_tptrain_2LP,num_fptrain_2LP);...
    A_fptrain_2LP,zeros(num_fptrain_2LP,num_tptrain_2LP),-1*eye(num_fptrain_2LP);
    zeros(1,num_bandfeatures),zeros(1,num_tptrain_2LP),ones(1,num_fptrain_2LP)];

LP.lb=zeros(size(LP.A,2),1);
LP.ub=[ur*ones(num_bandfeatures,1); ualpha*ones(num_tptrain_2LP,1); ubeta*ones(num_fptrain_2LP,1);];
LP.options = optimoptions('linprog','Display','iter','ConstraintTolerance',1e-5,'Algorithm','dual-simplex',...
    'MaxTime',300000,'MaxIterations',100*(2*num_tptrain_2LP+2*num_fptrain_2LP+num_bandfeatures),'Diagnostics','on');

tic % Start LP timer
[soln_r, soln_fval, soln_exitflag, soln_output, soln_lambda]=...
    linprog(LP.f,LP.A,LP.b,[],[],LP.lb,LP.ub,LP.options);
toc % Stop LP timer

soln_r(soln_r<0)=0; soln_r(soln_r>ur)=ur; % Get rid of erratic values (slightly below 0 or above uu)
r_band=soln_r(1:num_bandfeatures);
alpha_band=soln_r(num_bandfeatures+1:num_bandfeatures+num_tptrain_2LP);
beta_band=soln_r(num_bandfeatures+num_tptrain_2LP+1:end);
z_band=1-(10.^(-1*r_band)); % "z-score of each feature" component of solution
mindisc_truepeaks=1-(10.^(-1*alpha_band)); % "Min bound on true peaks" component of solution
maxdisc_falsepeaks=1-(10.^(-1*beta_band)); % "Max bound on false peaks" component of solution
bveclp=LP.b;

bandftind=(1:length(z_band))';
ft_band=[table(bandftind),ft_band,table(z_band)];
z_ess_thr=0.001;
ess_bandfeature_inds=find(ft_band.z_band>z_ess_thr);
ft_band_ess=ft_band(ess_bandfeature_inds,:);

%% Empirical TPR and FPR

h=zeros(num_bandfeatures,num_mciters);
tpr_mc=zeros(num_mciters,1);
fpr_mc=zeros(num_mciters,1);
for k=1:num_mciters
    for j=1:num_bandfeatures
        x=rand;
        if x<z_band(j)
            h(j,k)=1;
        end
    end
    Atrue_cur=A_tptrain_2LP(:,find(h(:,k)));
    tpr_mc(k)=length(find(sum(Atrue_cur,2)))/num_tptrain_2LP;    
    Atest_cur=A_fptest_2LP(:,find(h(:,k))); 
    fpr_mc(k)=length(find(sum(Atest_cur,2)))/num_fptest_2LP;    
end

mean_tpr_mc=mean(tpr_mc);
mean_fpr_mc=mean(fpr_mc);
stddev_tpr_mc=std(tpr_mc);
stddev_fpr_mc=std(fpr_mc);
relstddev_tpr_mc=stddev_tpr_mc./mean_tpr_mc;
relstddev_fpr_mc=stddev_fpr_mc./mean_fpr_mc;

%% Theoretical TPR and FPR

pvecremtrue_2LP=zeros(num_tptrain_2LP,1);
pvecftrain_2LP=zeros(num_fptrain_2LP,1);
pvecftest_2LP=zeros(num_fptest_2LP,1);
zcur=1-z_band;

for i=1:num_tptrain_2LP
    ff=find(A_tptrain_2LP(i,:));
    if ~isempty(ff)
        pvecremtrue_2LP(i)=1-prod(zcur(ff));
    end
end

for i=1:num_fptrain_2LP
    ff=find(A_fptrain_2LP(i,:));
    if ~isempty(ff)
        pvecftrain_2LP(i)=1-prod(zcur(ff));
    end
end

for i=1:num_fptest_2LP
    ff=find(A_fptest_2LP(i,:));
    if ~isempty(ff)
        pvecftest_2LP(i)=1-prod(zcur(ff));
    end
end

tpr_th=sum(pvecremtrue_2LP)/length(pvecremtrue_2LP);
fpr_th=sum(pvecftest_2LP)/length(pvecftest_2LP);

easytable_2LP=[tpr_th,mean_tpr_mc,fpr_th,mean_fpr_mc,stddev_tpr_mc,...
    stddev_fpr_mc,relstddev_tpr_mc,relstddev_fpr_mc];


%% Save everything

op_file=strcat('LPpwmbandrempeakssoln_rnathr5_regfactorpoint01sumbetalogscalepoint2_',ip_desc,'.mat');
save(op_file,'tprsing','fprsing','band_inds','ft_band','featuretable','nsam','auroc_rnathr_rem','rna_thr','pwmtable_sel_TFs','pvecthr',...
    'num_sel_TFs','num_pwmfeatures','rempeakinds','num_tptrain','num_fptrain','num_fptest','num_remtptrain','tprmargin','truepeaks','pwmpos_t',...
    'bsmtptrain','bsmfptrain','bsmfptest','bsmremtptrain','pwmpos_rem','pwmlen','maxfprbandfeature','mintpsfound','grpeakflagvec','num_bandfeatures',...
    'num_tptrain_2LP','num_fptrain_2LP','num_fptest_2LP','A_tptrain_2LP','A_fptrain_2LP','A_fptest_2LP','approx_maxprob_disceachfalsepeak',...
    'ffp','sigmabetabound','ur','ualpha','ubeta','bveclp','maxdisc_falsepeaks','mindisc_truepeaks','r_band','z_band','alpha_band','beta_band',...
    'z_ess_thr','ess_bandfeature_inds','ft_band_ess','num_mciters','pvecremtrue_2LP','pvecftrain_2LP','pvecftest_2LP','easytable_2LP');

savefig(pfig,strcat('fig_pwmconvexhull_minpoint01sumr_333sumbetalogscalepoint1_min3percbandpoint25fp5tp_rnathr_rempeaks_',ip_desc,'.fig'));

close all;


