
clear; close all; clc;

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
ipsets='allCS';

for ip_idx=1:num_cl
    ip_desc=ip_desc_list_cl{ip_idx};
    ipfilename='directpeaks_5000TLpeaks_sttpeak0_leftLPminseqsoln_intpoint_sumbeta.mat';
    cd(ip_desc);
    load(ipfilename);
    cd ..;

%     minseq_norev=minseq((1:2:height(minseq)),:);
    minseq_padded=cellfun(@(x) strcat('NNNNNN',x),minseq.mseq,'UniformOutput',false);
    % minseq_padded=minseq_padded(1:1000);

    num_ms=length(minseq_padded);

    hdmr_seq='GNACANNNTGTNC';
    ms_trimmed=cellfun(@(x) strrep(strtrim(strrep(x,'N',' ')),' ','N'),minseq.mseq,'UniformOutput',false);
    svec_hdmr=nwalign(ms_trimmed,hdmr_seq,'Alphabet','NT','ScoringMatrix',nuc44,'Glocal','true','GapOpen',30);

    cst=cell(num_ms,1);
    for i=1:num_ms
        minseq_padded{i}=upper(minseq_padded{i});
        curseq=minseq_padded{i};
        cst{i}=zeros(5,length(curseq)); % Store true peaks in binary form
        inds_A=find(curseq=='A'); cst{i}(:,inds_A)=repmat([1;0;0;0;0],1,length(inds_A));
        inds_C=find(curseq=='C'); cst{i}(:,inds_C)=repmat([0;1;0;0;0],1,length(inds_C));
        inds_G=find(curseq=='G'); cst{i}(:,inds_G)=repmat([0;0;1;0;0],1,length(inds_G));
        inds_T=find(curseq=='T'); cst{i}(:,inds_T)=repmat([0;0;0;1;0],1,length(inds_T));
        inds_N=find(curseq=='N'); cst{i}(:,inds_N)=repmat([0.25;0.25;0.25;0.25;0.25],1,length(inds_N));
    end

    svec_grpwm=zeros(num_ms,1);
    pwmpos=zeros(num_ms,1);
    pwmipname=strcat('GR_pwm.txt');
    pwmmat_tf_orig=readtable(pwmipname);
    pwmlen=height(pwmmat_tf_orig);
    if pwmlen>0
        pwmmatf=(table2array(pwmmat_tf_orig(:,2:end)))';
        pwmmatr=rot90(pwmmatf,2);
        pwmmatf=[pwmmatf; 0.25*ones(1,pwmlen)];
        pwmmatr=[pwmmatr; 0.25*ones(1,pwmlen)];
        %         pwmlen(p)=size(pwmmatf,2);
        for i=1:num_ms
            curmslen=length(minseq_padded{i});
            curmat=cst{i};
            if length(curmat)>length(pwmmatf)
                ssf=(curmat'*pwmmatf);
                ssr=(curmat'*pwmmatr);
                bbf=prod(cell2mat(arrayfun(@(k) circshift(ssf(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
                bbr=prod(cell2mat(arrayfun(@(k) circshift(ssr(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);

                smatf=bbf(1:curmslen-pwmlen+1)';
                smatr=bbr(1:curmslen-pwmlen+1)';
                smat=[smatf;smatr];
                [svec_grpwm(i),linind] = max(smat(:));
                %                 [fr(i,p),pwmpos_t(i,p)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
                [~,pwmpos(i)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
            else
                svec_grpwm(i)=0;
                pwmpos(i)=0;
            end
        end

    end
    
    minseq = [minseq,table(svec_hdmr,svec_grpwm)];

    cd(ip_desc);
    save(ipfilename,'A_fptest_leftLP','A_fptrain_leftLP','A_tptrain_leftLP',...
        'beta_dir','directpeakinds','easytable','feature_wts','maxdisc_falsepeaks','maxnumminseqs','maxprob_discfalsepeak','minprob_disctruepeak','minseq',...
        'num_directfeatures','num_ess_features','num_fptest_leftLP','num_fptrain_leftLP','num_mciters','num_tptrain_leftLP','pvecdirtrue_leftLP','pvecftest_leftLP',...
        'pvecftrain_leftLP','r_dir','sigmabetabound','truepeaks','ubeta','ur','z_dir','z_ess_thr','hdmr_seq','pwmmat_tf_orig','pwmpos');
    cd ..;

end

scorematlog=log(svec_grpwm);

figure; plot(sort(svec_hdmr,'descend')); title('Previous score using single homodimer sequence');

figure; plot(sort(svec_grpwm,'descend')); title('New scores using GR PWM');

figure; plot(sort(scorematlog,'descend')); title('New scores in log scale');

