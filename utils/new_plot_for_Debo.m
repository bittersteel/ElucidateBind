close all; clear;
clc;


ip_desc_list_cl={ % Use for sumbeta case
    % 'cis_GR_CS_NALM6_s1_peaks'; 
    % 'Meij_GR_CS_K562_s1_peaks'; 
    % 'cis_GR_CS_ALL54_s1_peaks';
    % 'cis_GR_CS_RS4_s1_peaks'; 
    % 'cis_GR_CS_THP1_s1_peaks'; 
    % 'cis_GR_CS_MSC_s1_peaks';


    % 'Meij_GR_CS_IMR90_s1_peaks';    
    % 'cis_GR_CS_BEAS2B_s1_peaks';
    % 'cis_GR_CS_A549_s1_peaks';
    % 'cis_GR_CS_MCF10A_s1_peaks';
    % 'Meij_GR_CS_U2OS_s1_peaks';  
    % 'cis_GR_CS_HEK293_s1_peaks'; 
    % 'cis_GR_CS_LNCaP_s1_peaks'; 
    % 'cis_GR_CS_ZR751_s1_peaks'; 
    'cis_GR_CS_MCF7_s1_peaks'; 
    % 'cis_GR_CS_VCaP_s1_peaks'; 
    % 'Meij_GR_exo_K562_s1_peaks';
    % 'Meij_GR_exo_U2OS_s1_peaks'; 
    % 'Meij_GR_exo_IMR90_s1_peaks';
% % %     
% %     
% %     'test_cis_BRCA_CS_MCF10A_peaks';
% %     'test_cis_BRD4_CS_MCF10A_peaks';
% %     'test_cis_MYC_CS_MCF10A_peaks';
% %     'test_cis_STAG2_CS_MCF10A_peaks';
% %     'test_cis_FOXA1_CS_MCF7_peaks';
% %     'test_cis_FOXA3_CS_MCF7_peaks';
% %     'test_cis_GATA3_CS_MCF7_peaks';
% %     'test_cis_NRF1_CS_MCF7_peaks';
    
    };

nbins=5;
num_cl=length(ip_desc_list_cl);

qseq1= 'CTCTCTCTCTCT'; % 'CACACACACACA' % 'CACACACACACACACA' or 'CAAACAAACAAACAAA'; %  % 'GGAGAGAGAG' or 'ACACACACACAC'
qseq2=seqrcomplement(qseq1);
qseqf1=strrep(strtrim(strrep(qseq1,'N',' ')),' ','.');
qseqf2=strrep(strtrim(strrep(qseq2,'N',' ')),' ','.');
qseqf1=strcat(qseqf1(1),'(?=',qseqf1(2:end),')');
qseqf2=strcat(qseqf2(1),'(?=',qseqf2(2:end),')');
qlen = length(qseq1);

tpr_qseq=zeros(num_cl,1);
fpr_qseq=zeros(num_cl,1);
npeaks=zeros(num_cl,1);
ntp=zeros(num_cl,1);
halfmslen=length(qseq1)/2; % avg mslen = 20bp
dvec_cl=cell(num_cl,1);
hitpeaks=cell(num_cl,1);
% figure;


pwmipname=strcat('GR_half_site.txt');
pwmmat_tf_orig=readtable(pwmipname);
grpwmlen=height(pwmmat_tf_orig);
pwmmatf=(table2array(pwmmat_tf_orig(:,2:end)))';
pwmmatr=rot90(pwmmatf,2);
pwmmatf=[pwmmatf; 0.25*ones(1,grpwmlen)];
pwmmatr=[pwmmatr; 0.25*ones(1,grpwmlen)];
num_reppeaks = zeros(num_cl,1);
mean_replen = zeros(num_cl,1);
max_replength = zeros(num_cl,1);
curcltable = cell(num_cl,1);


for cl_idx=1:num_cl   
    ip_desc=ip_desc_list_cl{cl_idx};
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
    tvec2=cellfun(@(x) closestval1(x,maxdist),tvec2,'UniformOutput',false); %zzz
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
    dvec_cl{cl_idx}=dvec;
    tvec=tvec1+tvec2; tvec(tvec>0)=1;
    fvec=fvec1+fvec2; fvec(fvec>0)=1;
    
    ntp(cl_idx)=sum(tvec);
    tpr_qseq(cl_idx)=ntp(cl_idx)/length(tvec);
    fpr_qseq(cl_idx)=sum(fvec)/length(fvec);
    npeaks(cl_idx)=max_numpeaks;
    hitpeak_inds = find(dvec);
    hitpos=dvec(hitpeak_inds);
    
%     subplot(num_cl,1,ip_idx); histogram(hitpos,'BinEdges',linspace(0,500,nbins+1));
%     ylabel(num2str(ip_idx));
%     
    

    hitpeaks{cl_idx}=[truepeaks(hitpeak_inds,:),table(hitpeak_inds,hitpos)];
    relhitpos=(hitpeaks{cl_idx}.hitpos+floor(length(qseq1)/2))./(hitpeaks{cl_idx}.len);

    hitpeaks{cl_idx}=[hitpeaks{cl_idx},table(relhitpos)];
    
    %% New code 
    
    cd(ip_desc);
    load('hitdatawithPWM_5000TLpeaks_sttpeak0.mat');
    cd ..;
    
    num_hitpeaks=length(hitpeak_inds);
    % variableInfo = whos('-file', hitdataPath);
    
    % mi = cell(n1,1);
    % sl = cell(n1,1);
    ss = cell(num_hitpeaks,1);
    pt = cell(num_hitpeaks,1); % plot table for each peak
    midpt_rad=300;
    
    x=(-midpt_rad:midpt_rad); % Window of peak we are interested in
    y=zeros(num_hitpeaks,length(x));
    
    cst=cell(num_hitpeaks,1);
    for i=1:num_hitpeaks
        curseq=hitpeaks{cl_idx}.seq{i};
%         curseq=minseq_padded{i};
        cst{i}=zeros(5,length(curseq)); % Store true peaks in binary form
        inds_A=find(curseq=='A'); cst{i}(:,inds_A)=repmat([1;0;0;0;0],1,length(inds_A));
        inds_C=find(curseq=='C'); cst{i}(:,inds_C)=repmat([0;1;0;0;0],1,length(inds_C));
        inds_G=find(curseq=='G'); cst{i}(:,inds_G)=repmat([0;0;1;0;0],1,length(inds_G));
        inds_T=find(curseq=='T'); cst{i}(:,inds_T)=repmat([0;0;0;1;0],1,length(inds_T));
        inds_N=find(curseq=='N'); cst{i}(:,inds_N)=repmat([0.25;0.25;0.25;0.25;0.25],1,length(inds_N));
    end
    
    bestmstable = table([],{},[],[],[],[],[],'VariableNames', {'bestmsi', 'mss', 'msbi','msloc','rel_msloc','msdistcen','msdistrepeat'});

    for i = 1:num_hitpeaks
        curpeakind = hitpeaks{cl_idx}.hitpeak_inds(i);
        curpeak = hitpeaks{cl_idx}.seq{i};
        curpeaklen = length(curpeak);
        curpeak_repeatloc = hitpeaks{cl_idx}.hitpos(i);
        % curpeaklen = length(curpeak{1});
        [~,mi,msloc] = find(findmatfull(curpeakind,:));
        mi = mi';
        msloc = msloc'; % minseq location in peak
        halflen = ceil(curpeaklen/2);
        dist_center = msloc-halflen; % Shift peaks by half their length to center the plots at their midpoint
        %     num_ms_hits_cur = length(mi);
        dist_repeat = msloc-curpeak_repeatloc;
        mss = minseq.mseq(mi);
        msbi = minseq.bi(mi);
        rel_msloc = msloc/hitpeaks{cl_idx}.len(i);
        ss{i} = table(mi,mss,msbi,msloc,rel_msloc,dist_center,dist_repeat);
        bestmstable(i,:) = ss{i}(1,:);
        
        labels = cell(1,length(x));
        gg = zeros(length(x),1);
        for j = 1:2*midpt_rad
            hh = find(dist_center==x(j));
            if ~isempty(hh)
                gg(j) = hh(1); % index of best (highest BI) minseq at location
                y(i,j) = msbi(gg(j)); % BI of best (highest BI) minseq at location
                labels{j} = mss(gg(j));
            end
            %         a[j]=
        end
        bi = y(i,:);
        pt{i} = table(x',bi',labels');
        
        %% Get stem plot
        %     figure
        %     hstem = stem(x,y(i,:),'.');
        %     title('Stem plot');
        %     xlabel('Position'); ylabel('MinSeq BI');
        
        %% Comment
        %     X_data = get(hstem,'XData');
        %     Y_data = get(hstem,'YData');
        %     Z_data = labels';
        %
        %     for labelID = 1:numel(X_data)
        %         text(X_data(labelID), Y_data(labelID) + 3, Z_data, 'HorizontalAlignment', 'center','rotation',90);
        %     end
        %% Zzzz
        
        svec_grpwm=zeros(num_hitpeaks,1);
        pwmpos=zeros(num_hitpeaks,1);
        curmat=cst{i};
        if length(curmat)>length(pwmmatf)
            ssf=(curmat'*pwmmatf);
            ssr=(curmat'*pwmmatr);
            bbf=prod(cell2mat(arrayfun(@(k) circshift(ssf(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
            bbr=prod(cell2mat(arrayfun(@(k) circshift(ssr(:,k),-(k-1)),1:size(ssf,2),'uni',0)),2);
            
            smatf=(bbf(1:curpeaklen-grpwmlen+1))';
            smatr=(bbr(1:curpeaklen-grpwmlen+1))';
            smat=[smatf;smatr];
            [svec_grpwm(i),linind] = max(smat(:));
            %                 [fr(i,p),pwmpos_t(i,p)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
            [~,pwmpos(i)] = ind2sub(size(smat),linind); % fr indicates whether the hit is a 'fwd' or 'rev' motif
        else
            svec_grpwm(i)=0;
            pwmpos(i)=0;
        end
        
    end

    hitpeaks{cl_idx,1} = [hitpeaks{cl_idx,1},bestmstable];
        
        %%
    queryseq1 = 'CA'; % 'CA' or 'CAAA'
    queryseq2=seqrcomplement(queryseq1);
    minreplen=12;
    

    [d1,p1] = cellfun(@(x) longestRepeat(x,queryseq1),truepeaks.seq,'UniformOutput',true);
    [d2,p2] = cellfun(@(x) longestRepeat(x,queryseq2),truepeaks.seq,'UniformOutput',true);
    d12 = [d1,d2];
    p12 = [p1,p2];
    [d,pi] = max(d12,[],2);
    % p = arrayfun(@(x,y) x(y), p12, pi);
    p=zeros(length(pi),1);
    for i=1:length(pi)
        p(i)=p12(i,pi(i));
            
    end
    peak_ind = find(d>=minreplen); % Peak indices for repeat containing peaks
    h=d(peak_ind);
    g=p(peak_ind);
    num_reppeaks(cl_idx)=length(h);
    if ~isempty(h)
        mean_replen(cl_idx)=mean(h);
        max_replength(cl_idx)=max(h);
    else
        mean_replen(cl_idx)=0;
        max_replength(cl_idx)=0;
    end
    rep_len=h;
    rep_loc=g;
    peak_center=truepeaks.relsummit(peak_ind);
    dist_reptocenter=abs(peak_center-rep_loc);
     
    yband = zeros(num_hitpeaks,length(x));
    for j = 1:num_hitpeaks
        % ky = hitpeaks{cl_idx}.hitpos(j) - ceil((hitpeaks{cl_idx}.len(j))/2); % Position of repeat wrt peak center
        ky = rep_loc(j) - ceil((hitpeaks{cl_idx}.len(j))/2); % Position of repeat wrt peak center

        if (ky>=-midpt_rad) && (ky<=midpt_rad)
            yband(j,ky-floor(rep_len/2)+midpt_rad+1:ky+floor(rep_len/2)+midpt_rad)=1;
        end
    end
    
    
    %% Plot heatmap peaks
    
    
    % Heatplot
    figure;
    h1 = heatmap(y,'Colormap',flipud(gray),'GridVisible','off');
    h1.XDisplayLabels = repmat({''}, 1, size(y, 2));
    h1.YDisplayLabels = repmat({''}, 1, size(y, 1));
    
    % Red plot of repeats

    ccmap = [1 1 1;
             1 0 0];
    figure;
    h3 = heatmap(yband,'Colormap',ccmap,'GridVisible','off','ColorbarVisible', 'off');
    h3.XDisplayLabels = repmat({''}, 1, size(yband, 2));
    h3.YDisplayLabels = repmat({''}, 1, size(yband, 1));

    % figure;
    % heatmap(yband,'Colormap',flipud(sky),'GridVisible','off');
    
    
    %% Scatter plots
    xx = hitpeaks{cl_idx,1}.rel_msloc;
    yy = hitpeaks{cl_idx,1}.relhitpos;
    zz = hitpeaks{cl_idx,1}.msbi;
    figure; 
    % row_ntpeaks=dataTipTextRow('Peaks',full(mseq_rs_ascbi.ntpeaks));
    % row_ms=dataTipTextRow('MinSeq',mseq_rs_ascbi.mseq_trimmed);
%     subplot(2,1,1);
    colormap(flipud(gray));
    splotmeandistbi=scatter(xx,yy,14,zz,"o",'filled'); 
    splotmeandistbi.DataTipTemplate.DataTipRows(1).Label = 'RelMSloc';
    splotmeandistbi.DataTipTemplate.DataTipRows(2).Label = 'RelHitpos';
    % splotmeandistbi.DataTipTemplate.DataTipRows(end+1)=row_ms;
    % splotmeandistbi.DataTipTemplate.DataTipRows(end+1)=row_ntpeaks;    
    xlabel('Relative location of MinSeq'); ylabel('Relative location of repeat'); 
    xlim([0 1]); ylim([0 1]); grid on; colormap;
    scattercb1=colorbar; ylabel(scattercb1,'MinSeq binding intensity','FontSize',12);
    hold on;
    plot([0, 1], [0, 1], 'k--'); % Diagonal 
    title('Scatter plot of Repeat location vs MinSeq location'); 
    hold off;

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



