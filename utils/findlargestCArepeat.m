clear; close all; clc;

ip_desc_list_cl={ % Use for sumbeta case    
    'cis_GR_CS_NALM6_s1_peaks'; % 1
    'cis_GR_CS_ALL54_s1_peaks'; % 2
    'cis_GR_CS_RS4_s1_peaks'; % 3 
    'cis_GR_CS_THP1_s1_peaks'; % 4
    'cis_GR_CS_MSC_s1_peaks'; % 5
    'Meij_GR_CS_IMR90_s1_peaks'; % 6    
    'cis_GR_CS_BEAS2B_s1_peaks'; % 7
    'cis_GR_CS_A549_s1_peaks'; % 8
    'cis_GR_CS_MCF10A_s1_peaks'; % 9
    'Meij_GR_CS_U2OS_s1_peaks'; % 10 
    'cis_GR_CS_HEK293_s1_peaks'; % 11
    'cis_GR_CS_LNCaP_s1_peaks'; % 12
    'cis_GR_CS_ZR751_s1_peaks'; % 13
    'cis_GR_CS_MCF7_s1_peaks'; % 14
    'cis_GR_CS_VCaP_s1_peaks'; % 15
    'Meij_GR_CS_K562_s1_peaks'; % 16
%     
%     'Meij_GR_exo_U2OS_s1_peaks'; % 15
%     'Meij_GR_exo_IMR90_s1_peaks'; % 16
%     'Meij_GR_exo_K562_s1_peaks'; % 17    
    };
ip_desc_list_cl_disp={ % Use for sumbeta case    
    'NALM6'; % 1
    'ALL54'; % 2
    'RS4'; % 3 
    'THP1'; % 4
    'MSC'; % 5
    'IMR90'; % 6    
    'BEAS2B'; % 7
    'A549'; % 8
    'MCF10A'; % 9
    'U2OS'; % 10 
    'HEK293'; % 11
    'LNCaP'; % 12
    'ZR751'; % 13
    'MCF7'; % 14
    'VCaP'; % 15
    'K562'; % 16
%     
%     'CE_U2OS'; % 15
%     'CE_IMR90'; % 16
%     'CE_K562'; % 17    
    };

num_cl=length(ip_desc_list_cl);
figure;
for ip_idx=1:num_cl   
    ip_desc=ip_desc_list_cl{ip_idx};
    cd(ip_desc);
    load('peakdata_5000TLpeaks_sttpeak0.mat');
    cd ..;    
    bseq1='CA'; bseq2='AC'; bseq3='GT'; bseq4='GT';
    peaks=truepeaks.seq;
    gg1=cellfun(@(x) findmaxreplen(x,bseq1),peaks);
    gg2=cellfun(@(x) findmaxreplen(x,bseq2),peaks);
    gg3=cellfun(@(x) findmaxreplen(x,bseq3),peaks);
    gg4=cellfun(@(x) findmaxreplen(x,bseq4),peaks);
    
    gg=[gg1,gg2,gg3,gg4];
    ggmax=max(gg,[],2);
    
    [gcounts,gr]=groupcounts(ggmax);
    subplot(num_cl,1,ip_idx); bar(gr,gcounts);
    ylabel(ip_desc_list_cl_disp{ip_idx});
    xlim([0,50]); ylim([0,5000]);
%     hYLabel = get(gca,'YLabel');
%     set(hYLabel,'rotation',0,'VerticalAlignment','middle')
end


