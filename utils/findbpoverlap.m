%% Find overlap between cooperative peaks in GR and ChIP peaks from that factor

clear; clc;
close all; 

%% Get GR ChIP peaks and identify TF-assisted GR peaks
thistfname='GRHL2';
clchosen='MCF7';
sampleno='s1';
cd(strcat('cis_GR_CS_',clchosen,'_s1_peaks'));
% cd('Meij_GR_CS_IMRR90_peaks');
load('LPpwmbandrempeakssoln_newrnathr5_regfactorpoint01sumbetalogscalepoint2_5000TLpeaks_sttpeak0_ftr2_0TFs_fprpoint1_maxsumtpr_ncapInf.mat');
load('hitdatawithPWM_5000TLpeaks_sttpeak0.mat','findmatfull','minseq','scoremat_t','scoremat_r');
cd ..;
sno=(1:height(truepeaks))';
% stdchr=cellfun(@standardizechr,truepeaks.chr,'UniformOutput',false); % Convert chr into standard length strings so they sort how you want them to.
chrstr=cellfun(@(x) strcat('chr',x),truepeaks.chr,'UniformOutput',false);
truepeaks=[table(sno,chrstr),truepeaks];
num_allgr=height(truepeaks);

commonpeakdistthr=250;
flank_length=10;
esstfind=find(ismember(ft_band_ess.tfname,thistfname));
esstfind=esstfind(end);
curbandftind=ft_band_ess.bandftind(esstfind);
origtfno=ft_band_ess.tfno(esstfind); tfpos=pwmpos_t(:,origtfno); curpwmlen=pwmlen(origtfno);
gginds=find(bsmremtptrain(:,curbandftind));
fmatrem=findmatfull(rempeakinds(gginds),:);
num_tf2assistedgr=length(gginds);
num_assistednontf2peaks=(length(rempeakinds))-num_tf2assistedgr;
truepeaks=[truepeaks,table(tfpos)];
maxequivqs=truepeaks.plog10p(end);

%% Find indices of all GR peaks containing the motif of TF2 at same FPR

svt=scoremat_t(:,origtfno); 
svf=scoremat_r(:,origtfno);
svfsorted=sort(svf,'descend');
svtsorted=sort(svt,'descend');


% targetfpr_fc=ft_band_ess.fprsing(esstfind); % Same FPR from indirect LP solution, i.e., feature FPR cutoff
% targetnfpeaks_fc=ceil(targetfpr_fc*length(svf));
% targetscore_fc=svfsorted(targetnfpeaks_fc);
% tf2motifgrinds_fc=find(svt>=targetscore_fc);
% num_tf2motifgrpeaks_fc=length(tf2motifgrinds_fc);

% svftrain=scoremat_r(1:num_fptrain_2LP,origtfno);
% svftrainsorted=sort(svftrain,'descend');
% targetfpr_fc=ft_band_ess.fprsing(esstfind);
% targetnfpeaks_fc=ceil(targetfpr_fc*length(svftrain));
% targetscore_fc=svftrainsorted(targetnfpeaks_fc);
% tf2motifgrinds_fc=find(svt>=targetscore_fc);
% num_tf2motifgrpeaks_fc=length(tf2motifgrinds_fc);

svremt=scoremat_t(rempeakinds,origtfno); 
svremtsorted=sort(svremt,'descend');
targetscore_fc=svremtsorted(num_tf2assistedgr);
tf2motifgrinds_fc=find(svt>=targetscore_fc);
num_tf2motifgrpeaks_fc=length(tf2motifgrinds_fc);


targetfpr_cc=0.1; % Constant FPR cutoff=0.1
targetnfpeaks_cc=ceil(targetfpr_cc*length(svf));
targetscore_cc=svfsorted(targetnfpeaks_cc);
tf2motifgrinds_cc=find(svt>=targetscore_cc);
num_tf2motifgrpeaks_cc=length(tf2motifgrinds_cc);

%% Get partner TF ChIP peaks from indirect set

cd('ChIP_data_partner_TFs');
tf2chippeaks=readtable(strcat('cis_',thistfname,'_CS_',clchosen,'_',sampleno,'.txt'));
tf2chippeaks.Properties.VariableNames([1 2 3 4 5])={'chrstr' 'stt' 'stp' 'name' 'score'};
tf2chippeaks=sortrows(tf2chippeaks,5,'descend');
num_equivqs_peaks=length(find(tf2chippeaks.score>=maxequivqs));
sno=(1:height(tf2chippeaks))';
tf2chippeaks=[table(sno),tf2chippeaks];

ntfchippeaks=num_allgr; tf2chippeaks=tf2chippeaks((1:ntfchippeaks),:); % Consider overlap with only top 5000 peaks of the partner
% ntfchippeaks=num_equivqs_peaks; tfchippeaks=tfchippeaks((1:ntfchippeaks),:); % Consider overlap with top N_qs peaks of the partner
% ntfchippeaks=height(tfchippeaks); tfchippeaks=tfchippeaks((1:ntfchippeaks),:); % Consider overlap with all chip peaks of the partner

len=tf2chippeaks.stp-tf2chippeaks.stt+1;
cen=tf2chippeaks.stt+ceil(len/2);
tf2chippeaks=[tf2chippeaks,table(len,cen)];
cd ..;

%% Find aligned sequences and logo

% tfmatchseqs=cell(num_tf2assistedgr,1);
% nearestmsind=zeros(num_tf2assistedgr,1);
% msabspos=Inf(num_tf2assistedgr,1);
% msrelpos=Inf(num_tf2assistedgr,1);
% nearestms=cell(num_tf2assistedgr,1);
% nearestbi=zeros(num_tf2assistedgr,1);
% for p=1:num_tf2assistedgr
%     peaklen=assistedpeaks_tf2.len(p);
%     cursttpos=max(1,assistedpeaks_tf2.tfpos(p)-flank_length);
%     curendpos=min(assistedpeaks_tf2.tfpos(p)+curpwmlen+flank_length-1,peaklen);
%     tfmatchseqs{p}=assistedpeaks_tf2.seq{p}(cursttpos:curendpos);
%     curpeakmseqhits=full(fmatrem(p,:));
%     curpeakmseqhits(find(curpeakmseqhits==0))=Inf;
%     [minval,tempvar]=min(abs(curpeakmseqhits-cursttpos));
%     if minval~=Inf
%         nearestmsind(p)=tempvar(1);
%         msabspos(p)=curpeakmseqhits(nearestmsind(p));
%         msrelpos(p)=msabspos(p)-cursttpos;
%         nearestms{p}=minseq.mseq{nearestmsind(p)};
%         nearestbi(p)=minseq.bi(nearestmsind(p));
%     end
% end
% assistedpeaks_tf2=[assistedpeaks_tf2,table(tfmatchseqs,msrelpos,msabspos,nearestmsind,nearestms,nearestbi)];
% 
% s1=seqlogo(tfmatchseqs,'Displaylogo','true','Alphabet','NT'); % Seqlogo format
% 
% % Additional alignment step: MOSTLY REDUNDANT
% alignedseqs=multialign(tfmatchseqs,'ScoringMatrix','NUC44','terminalGapAdjust',false);
% alignedseqs(alignedseqs=='N')='-';
% s2=seqlogo(alignedseqs,'Displaylogo','true'); % Seqlogo format

%% Annotate GR peaks with information about MinSeqs nearest to the best TF2 motif

tfmatchseqs=cell(num_allgr,1);
nearestmsind=zeros(num_allgr,1);
msabspos=Inf(num_allgr,1);
msrelpos=Inf(num_allgr,1);
nearestms=cell(num_allgr,1);
nearestbi=zeros(num_allgr,1);
for p=1:num_allgr
    peaklen=truepeaks.len(p);
    cursttpos=max(1,truepeaks.tfpos(p)-flank_length);
    curendpos=min(truepeaks.tfpos(p)+curpwmlen+flank_length-1,peaklen);
    tfmatchseqs{p}=truepeaks.seq{p}(cursttpos:curendpos);
    curpeakmseqhits=full(findmatfull(p,:));
    curpeakmseqhits(find(curpeakmseqhits==0))=Inf;
    [minval,tempvar]=min(abs(curpeakmseqhits-cursttpos));
    if minval~=Inf
        nearestmsind(p)=tempvar(1);
        msabspos(p)=curpeakmseqhits(nearestmsind(p));
        msrelpos(p)=msabspos(p)-cursttpos;
        nearestms{p}=minseq.mseq{nearestmsind(p)};
        nearestbi(p)=minseq.bi(nearestmsind(p));
    end
end
truepeaks=[truepeaks,table(tfmatchseqs,msrelpos,msabspos,nearestmsind,nearestms,nearestbi)];

%% Overlap calculation

minabsdist=Inf(num_allgr,1);
nearesttf2peakind=zeros(num_allgr,1);
nearestchippeaks=table;
for i=1:height(truepeaks)
    curpeakloc=truepeaks.stt(i)+truepeaks.relsummit(i); % Current GR peak center
    fccur=strcat('chr',truepeaks.chr{i}); % Current GR peak chromosome
    curchrchipinds = find(ismember(tf2chippeaks.chrstr,fccur)); % Indices of TF2 peaks in the same chromosome as current GR peak
    if ~isempty(curchrchipinds)
        curchrtf2locs=tf2chippeaks.cen(curchrchipinds);
        absdist=abs(curchrtf2locs-curpeakloc);
        [ddd,iii]=min(absdist);
        iii=iii(1);
        minabsdist(i)=ddd(1); % Minimum distance of current GR peak to any TF2 peak
        nearesttf2peakind(i)=curchrchipinds(iii); % Index of TF2 peak that is closest to current GR peak
        nearestchippeaks(i,:)=tf2chippeaks(nearesttf2peakind(i),:);
    end
    
end

truepeaks=[truepeaks,table(minabsdist,nearesttf2peakind)];
assistedpeaks=truepeaks(rempeakinds,:);
assistedpeaks_tf2=assistedpeaks(gginds,:); 
assistedpeaks_nontf2=assistedpeaks; assistedpeaks_nontf2(gginds,:)=[]; 
tf2motifgrpeaks_fc=truepeaks(tf2motifgrinds_fc,:);
tf2motifgrpeaks_cc=truepeaks(tf2motifgrinds_cc,:);

% All true peaks
ind_ov_allgr=find(truepeaks.minabsdist<=commonpeakdistthr);
locov_grpeaks=truepeaks(ind_ov_allgr,:);
nov_allgr=length(ind_ov_allgr);
fov_allgr=nov_allgr/num_allgr;

% Non-GR peaks not assigned to TF2
ind_ov_assistednontf2=find(assistedpeaks_nontf2.minabsdist<=commonpeakdistthr);
nov_assistednontf2=length(ind_ov_assistednontf2);
fov_assistednontf2=nov_assistednontf2/num_assistednontf2peaks;

% Peaks assigned to TF2 from indirect set
ind_ov_tf2assistedgr=find(assistedpeaks_tf2.minabsdist<=commonpeakdistthr);
nov_tf2assistedgr=length(ind_ov_tf2assistedgr);
f_tf2assistedgr=nov_tf2assistedgr/num_tf2assistedgr;

% Peaks containing the motif of TF2 in all GR peaks using the feature's FPR cutoff
ind_ov_tf2motifgr_fc=find(tf2motifgrpeaks_fc.minabsdist<=commonpeakdistthr);
nov_tf2motifgr_fc=length(ind_ov_tf2motifgr_fc);
f_tf2motifgr_fc=nov_tf2motifgr_fc/num_tf2motifgrpeaks_fc;

% Peaks containing the motif of TF2 in all GR peaks using constant FPR cutoff
ind_ov_tf2motifgr_cc=find(tf2motifgrpeaks_cc.minabsdist<=commonpeakdistthr);
nov_tf2motifgr_cc=length(ind_ov_tf2motifgr_cc);
f_tf2motifgr_cc=nov_tf2motifgr_cc/num_tf2motifgrpeaks_cc;

figure; 
subplot(5,1,1);
h1=histogram(assistedpeaks_tf2.minabsdist,'BinLimits',[0,25000],'BinWidth',commonpeakdistthr,'Normalization','probability'); 
ylim([0 1]);  title(strcat('Histogram of distance to nearest ChIP peak of ',{' '},thistfname,' for chosen TF2 peaks in indirect set'));
text(0.3,0.5,strcat('Total number of peaks=',num2str(num_tf2assistedgr),', Overlap=',num2str(f_tf2assistedgr)),'Units','Normalized');

subplot(5,1,2);
h2=histogram(truepeaks.minabsdist,'BinLimits',[0,25000],'BinWidth',commonpeakdistthr,'Normalization','probability'); 
ylim([0 1]); title(strcat('Histogram of distance to nearest ChIP peak of ',{' '},thistfname,' for all GR peaks'));
text(0.3,0.5,strcat('Total number of peaks=',num2str(num_allgr),', Overlap=',num2str(fov_allgr)),'Units','Normalized');

subplot(5,1,3);
h3=histogram(assistedpeaks_nontf2.minabsdist,'BinLimits',[0,25000],'BinWidth',commonpeakdistthr,'Normalization','probability'); 
ylim([0 1]); title(strcat('Histogram of distance to nearest ChIP peak of ',{' '},thistfname,' for all non-GR non-TF peaks in indirect set'));
text(0.3,0.5,strcat('Total number of peaks=',num2str(num_assistednontf2peaks),', Overlap=',num2str(fov_assistednontf2)),'Units','Normalized');

subplot(5,1,4);
h4=histogram(tf2motifgrpeaks_fc.minabsdist,'BinLimits',[0,25000],'BinWidth',commonpeakdistthr,'Normalization','probability'); 
ylim([0 1]); title(strcat('Histogram of distance to nearest ChIP peak of ',{' '},thistfname,' for all GR peaks containing TF2 motif at feature FPR cutoff'));
text(0.3,0.5,strcat('Total number of peaks=',num2str(num_tf2motifgrpeaks_fc),', Overlap=',num2str(f_tf2motifgr_fc)),'Units','Normalized');

subplot(5,1,5);
h5=histogram(tf2motifgrpeaks_cc.minabsdist,'BinLimits',[0,25000],'BinWidth',commonpeakdistthr,'Normalization','probability'); 
ylim([0 1]); title(strcat('Histogram of distance to nearest ChIP peak of ',{' '},thistfname,' for all GR peaks containing TF2 motif at constant FPR cutoff'));
text(0.3,0.5,strcat('Total number of peaks=',num2str(num_tf2motifgrpeaks_cc),', Overlap=',num2str(f_tf2motifgr_cc)),'Units','Normalized');

bptable=table(ntfchippeaks,num_tf2assistedgr,nov_tf2assistedgr,f_tf2assistedgr,num_tf2motifgrpeaks_fc,nov_tf2motifgr_fc,f_tf2motifgr_fc,...
    num_tf2motifgrpeaks_cc,nov_tf2motifgr_cc,f_tf2motifgr_cc,num_allgr,nov_allgr,fov_allgr,num_assistednontf2peaks,nov_assistednontf2,fov_assistednontf2);


%% PWMs of aligned TF2 sequences (can comment) 
% 
num_clus=2;

sq1=assistedpeaks_tf2.tfmatchseqs;
smat1=nwalign(sq1,sq1,'Alphabet','NT','ScoringMatrix',nuc44,'Glocal','true');
[clusalloc1,V,D] = spectralcluster(smat1,num_clus,'Distance','precomputed');
cinds1=cell(num_clus,1);
seqclus1=cell(num_clus,1);
for c=1:num_clus
    cinds1{c}=find(clusalloc1==c);
    seqclus1{c}=sq1(cinds1{c});  
end
% y1f=multialign(seqclus1{1},'ScoringMatrix','NUC44','terminalGapAdjust',true); % unweighted alignment
% y1r=multialign(seqclus1{2},'ScoringMatrix','NUC44','terminalGapAdjust',true); % unweighted alignment
y1f=multialign(seqclus1{1},'ScoringMatrix','NUC44','terminalGapAdjust',false,'GapOpen',100); % unweighted alignment
y1r=multialign(seqclus1{2},'ScoringMatrix','NUC44','terminalGapAdjust',false,'GapOpen',100); % unweighted alignment
sl1f=seqlogo(y1f,'Displaylogo','true','Alphabet','NT'); % Seqlogo format
sl1r=seqlogo(y1r,'Displaylogo','true','Alphabet','NT'); % Seqlogo format

sq2=locov_grpeaks.tfmatchseqs;
smat2=nwalign(sq2,sq2,'Alphabet','NT','ScoringMatrix',nuc44,'Glocal','true');
[clusalloc2,V,D] = spectralcluster(smat2,num_clus,'Distance','precomputed');
cinds2=cell(num_clus,1);
seqclus2=cell(num_clus,1);
for c=1:num_clus
    cinds2{c}=find(clusalloc2==c);
    seqclus2{c}=sq2(cinds2{c});  
end
% y2f=multialign(seqclus2{1},'ScoringMatrix','NUC44','terminalGapAdjust',true); % unweighted alignment
% y2r=multialign(seqclus2{2},'ScoringMatrix','NUC44','terminalGapAdjust',true); % unweighted alignment
y2f=multialign(seqclus2{1},'ScoringMatrix','NUC44','terminalGapAdjust',false,'GapOpen',100); % unweighted alignment
y2r=multialign(seqclus2{2},'ScoringMatrix','NUC44','terminalGapAdjust',false,'GapOpen',100); % unweighted alignment
sl2f=seqlogo(y2f,'Displaylogo','true','Alphabet','NT'); % Seqlogo format
sl2r=seqlogo(y2r,'Displaylogo','true','Alphabet','NT'); % Seqlogo format

% s3=seqlogo(truepeaks.tfmatchseqs,'Displaylogo','true','Alphabet','NT'); % Seqlogo format
% s4=seqlogo(assistedpeaks_nontf2.tfmatchseqs,'Displaylogo','true','Alphabet','NT'); % Seqlogo format

%% Other random stuff

% grhl2pwm=[0.528	0.114	0.244	0.114;
% 0.737	0.031	0.149	0.083;
% 0.738	0.009	0.13	0.123;
% 0.001	0.916	0.082	0.001;
% 0.202	0.446	0.002	0.35;
% 0.255	0.011	0.408	0.327;
% 0.001	0.001	0.997	0.001;
% 0.18	0.221	0.011	0.588;
% 0.214	0.256	0.021	0.509;
% 0.298	0.171	0.122	0.409;
% 0.37	0.05	0.271	0.308;
% 0.453	0.032	0.248	0.268;
% 0.001	0.975	0.004	0.02;
% 0.321	0.417	0.009	0.253;
% 0.409	0.006	0.383	0.203;
% 0.003	0.161	0.831	0.005;
% 0.155	0.143	0.03	0.672;
% 0.097	0.165	0.055	0.683;
% 0.126	0.251	0.121	0.502;
% 0.183	0.237	0.217	0.363;];
% 
% seqlogo(grhl2pwm');





