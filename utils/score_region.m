%% Script to score random sequences using GR PWM
clear; close all; clc;

    seqs={'CACACACACACACACAC';
          'ACACACACACACACACA';
          'CAAACAAACAAACAAAC';
          'AAACAAACAAACAAACA';
          'AACAAACAAACAAACAA';
          'ACAAACAAACAAACAAA';};
num_seqs=length(seqs);  

hdmr_seq='GNACANNNTGTNC';
svec_hdmr=nwalign(seqs,hdmr_seq,'Alphabet','NT','ScoringMatrix',nuc44,'Glocal','true','GapOpen',30);


cst=cell(num_seqs,1);
for i=1:num_seqs
    seqs{i}=upper(seqs{i});
    curseq=seqs{i};
    cst{i}=zeros(5,length(curseq)); % Store true peaks in binary form
    inds_A=find(curseq=='A'); cst{i}(:,inds_A)=repmat([1;0;0;0;0],1,length(inds_A));
    inds_C=find(curseq=='C'); cst{i}(:,inds_C)=repmat([0;1;0;0;0],1,length(inds_C));
    inds_G=find(curseq=='G'); cst{i}(:,inds_G)=repmat([0;0;1;0;0],1,length(inds_G));
    inds_T=find(curseq=='T'); cst{i}(:,inds_T)=repmat([0;0;0;1;0],1,length(inds_T));
    inds_N=find(curseq=='N'); cst{i}(:,inds_N)=repmat([0.25;0.25;0.25;0.25;0.25],1,length(inds_N));
end
  
svec_grpwm=zeros(num_seqs,1);
pwmpos=zeros(num_seqs,1);
% pwmipname=strcat('GR_half_site.txt');
pwmipname=strcat('GR_pwm.txt');
pwmmat_tf_orig=readtable(pwmipname);
pwmlen=height(pwmmat_tf_orig);

if pwmlen>0
    pwmmatf=(table2array(pwmmat_tf_orig(:,2:end)))';
    pwmmatr=rot90(pwmmatf,2);
    pwmmatf=[pwmmatf; 0.25*ones(1,pwmlen)];
    pwmmatr=[pwmmatr; 0.25*ones(1,pwmlen)];
    %         pwmlen(p)=size(pwmmatf,2);
    for i=1:num_seqs
        curseqlen=length(seqs{i});
        curmat=cst{i};
        if length(curmat)>=length(pwmmatf)
            ssf=(curmat'*pwmmatf);
            ssr=(curmat'*pwmmatr);
            bbf=prod(cell2mat(arrayfun(@(k) circshift(ssf(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
            bbr=prod(cell2mat(arrayfun(@(k) circshift(ssr(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
            
            smatf=bbf(1:curseqlen-pwmlen+1)';
            smatr=bbr(1:curseqlen-pwmlen+1)';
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

