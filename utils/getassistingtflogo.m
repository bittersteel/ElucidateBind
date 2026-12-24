%% Find overlap between cooperative peaks in GR and ChIP peaks from that factor

clear; clc;
close all; 

%% Get GR ChIP peaks and identify TF-assisted GR peaks
thistfname='GRHL2';
clchosen='MCF7';
cd(strcat('cis_GR_CS_',clchosen,'_s1_peaks'));
% cd('Meij_GR_CS_IMR90_peaks');
load('LPpwmbandrempeakssoln_newrnathr5_regfactorpoint01sumbetalogscalepoint2_5000TLpeaks_sttpeak0_ftr2_0TFs_fprpoint1_maxsumtpr_ncapInf.mat');
load('hitdatawithPWM_5000TLpeaks_sttpeak0.mat','findmatfull','minseq','scoremat_t','scoremat_r');
cd ..;
sno=(1:height(truepeaks))';
% stdchr=cellfun(@standardizechr,truepeaks.chr,'UniformOutput',false); % Convert chr into standard length strings so they sort how you want them to.
chrstr=cellfun(@(x) strcat('chr',x),truepeaks.chr,'UniformOutput',false);
truepeaks=[table(sno,chrstr),truepeaks];
num_allgr=height(truepeaks);

commonpeakdistthr=250;
flank_length=20;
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

%%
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
allrempeaks=truepeaks(rempeakinds,:); % All remaining peaks 
assistedpeaks_tf2=allrempeaks(gginds,:); % Peaks assisted by current factor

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
% sl1r=seqlogo(y1r,'Displaylogo','true','Alphabet','NT'); % Seqlogo format





