clear; clc;
close all;

ip_desc_list_cl={ % Use for all CS    
    'cis_GR_CS_NALM6_s1_peaks';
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
%     % 
%     'Meij_GR_exo_U2OS_s1_peaks'; % 15
%     'Meij_GR_exo_IMR90_s1_peaks'; % 16
%     'Meij_GR_exo_K562_s1_peaks'; % 17
    };

ip_desc_list_form_cl={ % Use for sumbeta case  
    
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
%     'Exo\_U2OS'; % 15
%     'Exo\_IMR90'; % 16
%     'Exo\_K562'; % 17
    };
num_cl=length(ip_desc_list_cl);
rseqt=cell(num_cl,1);
for ip_idx=1:num_cl
    cd(ip_desc_list_cl{ip_idx});
    rseqt{ip_idx}=readtable('pwm_with_RNAseq.xlsx');
    curt=rseqt{ip_idx};
    curt.Properties.VariableNames = ["gene_id","gname","gdbd",append("TPM_",ip_desc_list_form_cl{ip_idx}),append("FPKM_",ip_desc_list_form_cl{ip_idx})];
    if ip_idx==1
        C=curt;
    else
        C=outerjoin(C,curt,'Keys',{'gene_id','gname','gdbd'},'MergeKeys',true);
    end
    cd ..;
end
writetable(C,'RNAseq_comb.xlsx');


