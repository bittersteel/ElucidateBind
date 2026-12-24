
clear all; close all; clc;
genome_len='genome_length_hg38.txt'; % Make sure to specify the correct genome version in 'get_seq_chr.m'
[chrnum,chr_lenx]=textread(genome_len,'%s\t%d%*[^\n]','headerlines',0);
chr_len=containers.Map;
for i=1:length(chrnum)
    chr_len(chrnum{i})=chr_lenx(i);
end

% ip_desc_list={'Meij_GR_U2OS_peaks_hg19'; % Meijsing cell lines: hg19
%     'Meij_GR_IMR90_peaks_hg19';
%     'Meij_GR_K562_peaks_hg19';};
% 
ip_desc_list={
    
    
%     'Meij_GR_exo_U2OS_s1_peaks'; % Meijsing ChIP-exo cell lines: converted to hg38 via liftover
%     'Meij_GR_exo_IMR90_s1_peaks';
%     'Meij_GR_exo_K562_s1_peaks';
% 
%     'Meij_GR_CS_U2OS_s1_peaks'; % Meijsing ChIP-Seq cell lines: converted to hg38 via liftover
%     'Meij_GR_CS_IMR90_s2_peaks';
%     'Meij_GR_CS_K562_s2_peaks';
%     
%     'cis_GR_CS_A549_s1_peaks'; 
%     'cis_GR_CS_ALL54_s1_peaks';
%     'cis_GR_CS_BEAS2B_s1_peaks';
%     'cis_GR_CS_HEK293_s1_peaks';
%     'cis_GR_CS_LNCaP_s1_peaks';
%     'cis_GR_CS_MCF7_s1_peaks';
    'cis_GR_CS_MCF10A_s1_peaks';
%     'cis_GR_CS_MSC_s1_peaks';
%     'cis_GR_CS_RS4_s1_peaks';
%     'cis_GR_CS_THP1_s1_peaks';
%     'cis_GR_CS_U2OS_s1_peaks';
%     'cis_GR_CS_ZR751_s1_peaks';
%     'cis_GR_CS_VCaP_s1_peaks'; 
%     'cis_GR_CS_NALM6_s1_peaks';
%         
%     'cis_ESR1_CS_MCF7_s1_peaks'; % Cistrome ER cell lines
%     'cis_ESR1_CS_MCF7_s2_peaks';
%     'cis_ESR1_CS_MCF7_s3_peaks';
%     'cis_ESR1_CS_ZR751_s1_peaks';
%     'cis_ESR1_CS_ZR751_s2_peaks';
%     'cis_ESR1_CS_ZR751_s3_peaks';
%     'cis_ESR1_CS_ZR751_s4_peaks';
%     'Jul_ESR1_CS_BCells_t1_peaks';
%     'Jul_ESR1_CS_BCells_t2_peaks';
%     'Jul_ESR1_CS_BCells_t3_peaks';
%     'Jul_ESR1_CS_BCells_t4_peaks';

%     'test_cis_BRCA_CS_MCF10A_peaks';
%     'test_cis_BRD4_CS_MCF10A_peaks';
%     'test_cis_MYC_CS_MCF10A_peaks';
%     'test_cis_STAG2_CS_MCF10A_peaks';
%     'test_cis_FOXA1_CS_MCF7_peaks';
%     'test_cis_FOXA3_CS_MCF7_peaks';
%     'test_cis_GATA3_CS_MCF7_peaks';
%     'test_cis_NRF1_CS_MCF7_peaks';
    
%     'cis_GR_CS_BEAS2B_sdex7a_peaks';
%     'cis_GR_CS_BEAS2B_sdex7c_peaks';
%     'cis_GR_CS_BEAS2B_stnfdex9c_peaks';
%     'cis_GR_CS_BEAS2B_stnfdex9d_peaks';
%     'cis_GR_CS_BEAS2B_sveh2b_peaks';
%     'cis_GR_CS_BEAS2B_sveh2d_peaks';
    % 
    % 'SN_U2OS';
    % 'SN_VCAP';
    
    };

for ip_idx=1:length(ip_desc_list)    
    ip_desc=ip_desc_list{ip_idx};
    max_peaklen=nan; max_numpeaks=5000; rand_shift=2000; first_peak_idx=0; % first_peak_idx=0; % for normal case
    max_numrandpeaks=max_numpeaks; avg_peaklen=0;
    op_file=strcat('peakdata_',num2str(max_numpeaks),'TLpeaks_sttpeak',num2str(first_peak_idx),'.mat');
    
    cd(ip_desc);
    ip_bed_file=strcat(ip_desc,'.txt'); %'NA_peaks.txt';
    
    % peak_text_file=strcat(ip_desc_list{ip_idx},'_top',num2str(max_numpeaks),'shortseqs.txt');   
    
    % [chr,strt,stp,lpeak,abs_summit,pileup,plog10p,fe,fdr,sname]=textread(bed_file,...
    %     '%s\t%d\t%d\t%d\t%d\t%d\t%f\t%f\t%f\t%s%*[^\n]','headerlines',0,'bufsize',16000);
    
    [chr,stt,stp,sname,plog10p]=textread(ip_bed_file,...
        '%s\t%d\t%d\t%s\t%f%*[^\n]','headerlines',0,'bufsize',16000);
    
    cd ..; 
    
    max_numpeaks=min(max_numpeaks,(length(chr)-first_peak_idx));
    % Get rid of repeat peaks
    [~,snidx]=unique(sname,'stable');
    chr=chr(snidx);
    stt=stt(snidx);
    stp=stp(snidx);
    plog10p=plog10p(snidx);
    sname=sname(snidx);
    
    for ii=1:length(chr)
        chr{ii}=regexprep(chr{ii},'chr','');
    end
    
    % Sort by plog10p
    [~,inx3]=sort(plog10p,'descend');
    chr=chr(inx3);
    stt=stt(inx3);
    stp=stp(inx3);
    plog10p=plog10p(inx3);
    sname=sname(inx3);
    len=stp-stt+1;
%     abssummit=floor((stt+stp)/2); % fix abssummit to be the center of the peak
    relsummit=ceil(len/2);
    avg_peaklen=mean(len(1:max_numpeaks));
    
    tot_numpeaks=length(chr);
%     max_numpeaks=min(max_numpeaks,tot_numpeaks);
    seq=cell(tot_numpeaks,1);
    rseq1=cell(tot_numpeaks,1); % random training peaks
    rseq2=cell(tot_numpeaks,1); % random test peaks
    rseq3=cell(tot_numpeaks,1); % random training peaks
    rseq4=cell(tot_numpeaks,1); % random test peaks
    flen=zeros(tot_numpeaks,1);
    
%     fid1=fopen(peak_text_file,'w');
    for ii=1:tot_numpeaks % length(chr2)
        
        if any(strcmp(chrnum,chr{ii}))

            if stt(ii)>0 && stp(ii)<chr_len(chr{ii})
                A=get_seq_chr(chr{ii},stt(ii),stp(ii)); % get true peak sequence
                if isempty(strfind(A,'N'))
%                     fprintf(fid1,'%s\t%d\t%d\t%d\t%d\t%f\t%s\n',...
%                         chr{ii},stt(ii),stp(ii),len(ii),relsummit(ii),plog10p(ii),A);
                    seq{ii}=A;
                end
            end
            
            if stt(ii)+rand_shift+avg_peaklen-1<chr_len(chr{ii})
                B=get_seq_chr(chr{ii},stt(ii)+rand_shift,stt(ii)+rand_shift+avg_peaklen-1); % get shifted random region sequence
                flen(ii)=length(B);
                if isempty(strfind(B,'N'))
%                     rseq{ii}=B; % Shift by 'randshift (1000 bp)'
                    rseq1{ii}=B(randperm(flen(ii))); % Shift by 'randshift (1000 bp)' and scramble
                    rseq2{ii}=B(randperm(flen(ii))); % Shift by 'randshift (1000 bp)' and scramble
                    rseq3{ii}=B(randperm(flen(ii))); % Shift by 'randshift (1000 bp)' and scramble
                    rseq4{ii}=B(randperm(flen(ii))); % Shift by 'randshift (1000 bp)' and scramble
                end
            end
            
        end
    end
%     fclose(fid1);
    
    
    truepeaks=table(chr,stt,stp,len,relsummit,plog10p,seq);
    rinds=find(~cellfun(@isempty,seq));
    truepeaks=truepeaks(rinds,:);
    max_numpeaks=min(max_numpeaks,(length(rinds)-first_peak_idx));
    truepeaks=truepeaks(first_peak_idx+1:first_peak_idx+max_numpeaks,:);
    
    rinds1=find(~cellfun(@isempty,rseq1)); rseq1=rseq1(rinds1);
    rinds2=find(~cellfun(@isempty,rseq2)); rseq2=rseq2(rinds2);
    rinds3=find(~cellfun(@isempty,rseq3)); rseq3=rseq3(rinds3);
    rinds4=find(~cellfun(@isempty,rseq4)); rseq4=rseq4(rinds4);
    max_numrandpeaks=min(max_numrandpeaks,(length(rinds1)-first_peak_idx));
    
    seq=[rseq1(first_peak_idx+1:first_peak_idx+max_numrandpeaks);rseq2(first_peak_idx+1:first_peak_idx+max_numrandpeaks); ...
        rseq3(first_peak_idx+1:first_peak_idx+max_numrandpeaks);rseq4(first_peak_idx+1:first_peak_idx+max_numrandpeaks)];
    
    stt=stt+rand_shift; stp=stp+rand_shift; len=flen; relsummit=ceil(len/2);
    randpeaks=table(chr,stt,stp,len,relsummit,plog10p);
    randpeaks=randpeaks(rinds1,:);    
    randpeaks=[randpeaks(first_peak_idx+1:first_peak_idx+max_numrandpeaks,:);randpeaks(first_peak_idx+1:first_peak_idx+max_numrandpeaks,:); ...
        randpeaks(first_peak_idx+1:first_peak_idx+max_numrandpeaks,:);randpeaks(first_peak_idx+1:first_peak_idx+max_numrandpeaks,:);];
    randpeaks=[randpeaks,table(seq)];
    
    cd(ip_desc);
    save(op_file,'truepeaks','randpeaks','max_numpeaks','max_numrandpeaks','max_peaklen','first_peak_idx');    
    cd ..;

end