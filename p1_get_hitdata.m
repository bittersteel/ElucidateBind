%% Score peaks using PWMs

clear; clc; 

%% Input peaks

ippeak_desc='5000TLpeaks_sttpeak0';
peakdatafilename=strcat('peakdata_',ippeak_desc,'.mat');
load(peakdatafilename);

minseqfilename='minseqs.txt';
[mseq,bi]=textread(minseqfilename,'%s\t%f%*[^\n]','headerlines',1); 
minseq=table(mseq,bi);
maxnumminseqs=length(mseq);
maxhalfmslen=length(minseq.mseq{1})/2;
maxdist=floor((max_peaklen/2)-maxhalfmslen);

%% Get hitdata

cseq=truepeaks.seq;
num_truepeaks=height(truepeaks);
findmatfull=sparse(num_truepeaks,maxnumminseqs);
for i=1:maxnumminseqs
    queryseq=mseq{i};
    queryseq=strrep(strtrim(strrep(queryseq,'N',' ')),' ','.');
    queryseq=strcat(queryseq(1),'(?=',queryseq(2:end),')');
%     avec=regexp(cseq,queryseq,'once');
    avec=regexp(cseq,queryseq);
    avec(cellfun(@isempty,avec)) = {0};
    avec=cellfun(@(x) closestval1(x,maxdist),avec,'UniformOutput',false);
    findmatfull(:,i) = cell2mat(avec);
end
spval_t=nnz(findmatfull)/(num_truepeaks*maxnumminseqs);

cseq=randpeaks.seq;
num_randpeaks=height(randpeaks);
findmatrand=sparse(num_randpeaks,maxnumminseqs);
for i=1:maxnumminseqs
    queryseq=mseq{i};
    queryseq=strrep(strtrim(strrep(queryseq,'N',' ')),' ','.');
    queryseq=strcat(queryseq(1),'(?=',queryseq(2:end),')');
%     avec=regexp(cseq,queryseq,'once');
    avec=regexp(cseq,queryseq);
    avec(cellfun(@isempty,avec)) = {0};
    avec=cellfun(@(x) closestval1(x,maxdist),avec,'UniformOutput',false);
    findmatrand(:,i) = cell2mat(avec);
end
spval_f=nnz(findmatrand)/(num_randpeaks*maxnumminseqs);

%% Store peaks in binary form

p_seq=truepeaks.seq;
cst=cell(num_truepeaks,1);
for i=1:num_truepeaks
    p_seq{i}=upper(p_seq{i});
    curseq=p_seq{i};
    cst{i}=zeros(4,length(curseq)); % Store true peaks in binary form
    inds_A=find(curseq=='A'); cst{i}(:,inds_A)=repmat([1;0;0;0],1,length(inds_A));
    inds_C=find(curseq=='C'); cst{i}(:,inds_C)=repmat([0;1;0;0],1,length(inds_C));
    inds_G=find(curseq=='G'); cst{i}(:,inds_G)=repmat([0;0;1;0],1,length(inds_G));
    inds_T=find(curseq=='T'); cst{i}(:,inds_T)=repmat([0;0;0;1],1,length(inds_T));
end

p_seq=randpeaks.seq;
csr=cell(num_randpeaks,1);
for i=1:num_randpeaks
    p_seq{i}=upper(p_seq{i});
    curseq=p_seq{i};
    csr{i}=zeros(4,length(curseq)); % Store random peaks in binary form
    inds_A=find(curseq=='A'); csr{i}(:,inds_A)=repmat([1;0;0;0],1,length(inds_A));
    inds_C=find(curseq=='C'); csr{i}(:,inds_C)=repmat([0;1;0;0],1,length(inds_C));
    inds_G=find(curseq=='G'); csr{i}(:,inds_G)=repmat([0;0;1;0],1,length(inds_G));
    inds_T=find(curseq=='T'); csr{i}(:,inds_T)=repmat([0;0;0;1],1,length(inds_T));
end

%% Input PWMs and score each peak

% cd('TF_motifs');
pwmtable=readtable('pwmlist_withTFfamily.xlsx','Sheet',1);
% pwmtable=pwmtable(1:100,:);
num_pwms=height(pwmtable);

scoremat_t=zeros(num_truepeaks,num_pwms);
scoremat_r=zeros(num_randpeaks,num_pwms);
pwmpos_t=zeros(num_truepeaks,num_pwms);
% pwmpos_r=zeros(num_randpeaks,num_pwms);
pwmlen=zeros(num_pwms,1);
% fr=zeros(num_peaks,num_pwms);
pwmf=cell(num_pwms,1);
pwmr=cell(num_pwms,1);
cd('PWMs');
for p=1:num_pwms
    ipname=strcat(pwmtable.Motif_ID{p},'.txt');
    if exist(ipname,'File')
        pwmmat_tf_orig=readtable(ipname);
        pwmlen(p)=height(pwmmat_tf_orig);
        if pwmlen(p)>0
            pwmmatf=(table2array(pwmmat_tf_orig(:,2:end)))';
            pwmmatr=rot90(pwmmatf,2);
            pwmf{p}=pwmmatf;
            pwmr{p}=pwmmatr;
            %         pwmlen(p)=size(pwmmatf,2);
            for i=1:num_truepeaks
                curmat=cst{i};
                if length(curmat)>length(pwmmatf)
                    ssf=(curmat'*pwmmatf);
                    ssr=(curmat'*pwmmatr);
                    bbf=prod(cell2mat(arrayfun(@(k) circshift(ssf(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
                    bbr=prod(cell2mat(arrayfun(@(k) circshift(ssr(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
                    
                    smatf=bbf(1:truepeaks.len(i)-pwmlen(p)+1)';
                    smatr=bbr(1:truepeaks.len(i)-pwmlen(p)+1)';
                    smat=[smatf;smatr];
                    [scoremat_t(i,p),linind] = max(smat(:));
                    %                 [fr(i,p),pwmpos_t(i,p)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
                    [~,pwmpos_t(i,p)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
                else
                    scoremat_t(i,p)=0;
                    pwmpos_t(i,p)=0;
                end
            end
            
            for i=1:num_randpeaks
                
                curmat=csr{i};
                if length(curmat)>=length(pwmmatf)
                    ssf=(curmat'*pwmmatf);
                    ssr=(curmat'*pwmmatr);
                    bbf=prod(cell2mat(arrayfun(@(k) circshift(ssf(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
                    bbr=prod(cell2mat(arrayfun(@(k) circshift(ssr(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
                    
                    smatf=bbf(1:randpeaks.len(i)-pwmlen(p)+1)';
                    smatr=bbr(1:randpeaks.len(i)-pwmlen(p)+1)';
                    smat=[smatf;smatr];
                    [scoremat_r(i,p),linind] = max(smat(:));
                    %                         [fr(i,p),pwmpos_r(i,p)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
                    %                 [~,pwmpos_r(i,p)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
                else
                    scoremat_r(i,p)=0;
                    %                 pwmpos_r(i,p)=0;
                end
            end
        end
    end
end
cd ..;
pwmtable=[pwmtable,table(pwmlen,pwmf,pwmr)];
op_file=strcat('hitdatawithPWM_',ippeak_desc,'.mat');

save(op_file,'minseq','maxnumminseqs','truepeaks','findmatfull','randpeaks','findmatrand','num_pwms',...
    'num_truepeaks','num_randpeaks','pwmtable','pwmlen','pwmpos_t','scoremat_t','scoremat_r','spval_t',...
    'spval_f','maxhalfmslen','maxdist','max_peaklen','-v7.3');
%     cd ..;

function yret = closestval1(xarr,mp)
    [~,iclosest]=min(abs(xarr-mp));
    yret=xarr(iclosest);
end



