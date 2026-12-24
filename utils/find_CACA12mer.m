

clear; clc;
% close all;

ip_desc_list_cl={ % Use for sumbeta case
%     'cis_GR_CS_NALM6_s1_peaks'; 
%     'Meij_GR_CS_K562_s1_peaks'; 
%     'cis_GR_CS_ALL54_s1_peaks';
%     'cis_GR_CS_RS4_s1_peaks'; 
%     'cis_GR_CS_THP1_s1_peaks'; 
%     'cis_GR_CS_MSC_s1_peaks';
%     'Meij_GR_CS_IMR90_s1_peaks';    
%     'cis_GR_CS_BEAS2B_s1_peaks';
%     'cis_GR_CS_A549_s1_peaks';
    % 'cis_GR_CS_MCF10A_s1_peaks';
%     'Meij_GR_CS_U2OS_s1_peaks';  
%     'cis_GR_CS_HEK293_s1_peaks'; 
%     'cis_GR_CS_LNCaP_s1_peaks'; 
%     'cis_GR_CS_ZR751_s1_peaks'; 
    'cis_GR_CS_MCF7_s1_peaks'; 
%     'cis_GR_CS_VCaP_s1_peaks'; 
% %     'Meij_GR_exo_U2OS_peaks'; 
% %     'Meij_GR_exo_IMR90_peaks';
% %     'Meij_GR_exo_K562_peaks';
%     
%     'test_cis_BRCA_CS_MCF10A_peaks';
%     'test_cis_BRD4_CS_MCF10A_peaks';
%     'test_cis_MYC_CS_MCF10A_peaks';
%     'test_cis_STAG2_CS_MCF10A_peaks';
%     'test_cis_FOXA1_CS_MCF7_peaks';
%     'test_cis_FOXA3_CS_MCF7_peaks';
%     'test_cis_GATA3_CS_MCF7_peaks';
%     'test_cis_NRF1_CS_MCF7_peaks';
    
    };

nbins=5;
num_cl=length(ip_desc_list_cl);

qseq1= 'CACACACACACACACA'; % 'CACACACACACACACA' or 'CAAACAAACAAACAAA'; %  % 'GGAGAGAGAG' or 'ACACACACACAC'
qseq2=seqrcomplement(qseq1);
qseqf1=strrep(strtrim(strrep(qseq1,'N',' ')),' ','.');
qseqf2=strrep(strtrim(strrep(qseq2,'N',' ')),' ','.');
qseqf1=strcat(qseqf1(1),'(?=',qseqf1(2:end),')');
qseqf2=strcat(qseqf2(1),'(?=',qseqf2(2:end),')');

tpr_qseq=zeros(num_cl,1);
fpr_qseq=zeros(num_cl,1);
npeaks=zeros(num_cl,1);
ntp=zeros(num_cl,1);
halfmslen=10; % avg mslen = 20bp
dvec_cl=cell(num_cl,1);
hitpeaks=cell(num_cl,1);
figure;

for ip_idx=1:num_cl   
    ip_desc=ip_desc_list_cl{ip_idx};
    cd(ip_desc);
    load('peakdata_5000TLpeaks_sttpeak0.mat');
    cd ..;
    maxdist=truepeaks.relsummit(1)-halfmslen;
    cseq=truepeaks.seq;
    rseq=randpeaks.seq;
    
    
%     tvec1=regexp(cseq,qseqf1,'once'); %yyy
    tvec1=regexp(cseq,qseqf1); %zzz
    tvec1(cellfun(@isempty,tvec1)) = {0};
    tvec1=cellfun(@(x) closestval1(x,maxdist),tvec1,'UniformOutput',false); %zzz
    tvec1=cell2mat(tvec1); 
    dvec1=tvec1;
    tvec1(tvec1>0)=1;
    fvec1=regexp(rseq,qseqf1,'once');
    fvec1(cellfun(@isempty,fvec1)) = {0};
    fvec1=cell2mat(fvec1); 
    fvec1(fvec1>0)=1;
    
%     tvec2=regexp(cseq,qseqf2,'once'); %yyy
    tvec2=regexp(cseq,qseqf2); %zzz
    tvec2(cellfun(@isempty,tvec2)) = {0};
    tvec2=cellfun(@(x) closestval1(x,maxdist) ...
        ...
        ,tvec2,'UniformOutput',false); %zzz
    tvec2=cell2mat(tvec2); 
    dvec2=tvec2;
    tvec2(tvec2>0)=1;
    fvec2=regexp(rseq,qseqf2,'once');


    fvec2(cellfun(@isempty,fvec2)) = {0};
    fvec2=cell2mat(fvec2); 
    fvec2(fvec2>0)=1;
    
    dvec=[dvec1,dvec2];
    [~,minfrii]=min(abs(dvec-maxdist),[],2);
    linidx = sub2ind(size(dvec),(1:numel(minfrii)).',minfrii); 
    dvec=dvec(linidx);    
    dvec_cl{ip_idx}=dvec;
    tvec=tvec1+tvec2; tvec(tvec>0)=1;
    fvec=fvec1+fvec2; fvec(fvec>0)=1;
    
    ntp(ip_idx)=sum(tvec);
    tpr_qseq(ip_idx)=ntp(ip_idx)/length(tvec);
    fpr_qseq(ip_idx)=sum(fvec)/length(fvec);
    npeaks(ip_idx)=max_numpeaks;
    hitpos=dvec(find(dvec));
    
    subplot(num_cl,1,ip_idx); histogram(hitpos,'BinEdges',linspace(0,500,nbins+1));
    ylabel(num2str(ip_idx));
    
    

    hitpeaks{ip_idx}=[truepeaks(find(dvec),:),table(hitpos)];
    relhitpos=(hitpeaks{ip_idx}.hitpos+floor(length(qseq1)/2))./(hitpeaks{ip_idx}.len);

    hitpeaks{ip_idx}=[hitpeaks{ip_idx},table(relhitpos)]
end

hittable=table(ip_desc_list_cl,npeaks,tpr_qseq,fpr_qseq,ntp);

ip_desc_list_cl_disp=strrep(ip_desc_list_cl,'_','\_');
X = categorical(ip_desc_list_cl_disp);
figure; bar(X,[hittable.tpr_qseq,hittable.fpr_qseq]);
title(strcat('TPR and FPR of',{' '},qseq1)); legend({'TPR';'FPR'});
xtickangle(90);


function yret = closestval1(xarr,mp)
    [~,iclosest]=min(abs(xarr-mp));
    yret=xarr(iclosest);
end

% w=20;
% d_inds = find(dvec);
% peaks_sel=truepeaks(d_inds,:);
% dpos_nz = dvec(d_inds);
% num_pattern=length(d_inds);
% pseq=cell(num_pattern,1);
% for d = 1:num_pattern
%     i=d_inds(d);
%     j=dpos_nz(d);
%     sttpos=max(1,j-w);
%     endpos=min(truepeaks.len(i),j+2*w-1);
%     pseq{d}=truepeaks.seq{i}(sttpos:endpos);
% end




