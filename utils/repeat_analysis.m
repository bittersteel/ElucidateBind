%% Script to analyze peaks with repeats and get repeat statistics

close all; 
clear;
clc;


cell_line={ % Use for sumbeta case
    'cis_GR_CS_NALM6_s1_peaks'; 
    'Meij_GR_CS_K562_s1_peaks'; 
    'cis_GR_CS_ALL54_s1_peaks';
    'cis_GR_CS_RS4_s1_peaks'; 
    'cis_GR_CS_THP1_s1_peaks'; 
    'cis_GR_CS_MSC_s1_peaks';
    'Meij_GR_CS_IMR90_s1_peaks';    
    'cis_GR_CS_BEAS2B_s1_peaks';
    'cis_GR_CS_A549_s1_peaks';
    'cis_GR_CS_MCF10A_s1_peaks';
    'Meij_GR_CS_U2OS_s1_peaks';  
    'cis_GR_CS_HEK293_s1_peaks'; 
    'cis_GR_CS_LNCaP_s1_peaks'; 
    'cis_GR_CS_ZR751_s1_peaks'; 
    'cis_GR_CS_MCF7_s1_peaks'; 
    'cis_GR_CS_VCaP_s1_peaks'; 
    'Meij_GR_exo_K562_s1_peaks';
    'Meij_GR_exo_U2OS_s1_peaks'; 
    'Meij_GR_exo_IMR90_s1_peaks';
    
    };

qseq1 = 'CAAA'; % 'CA' or 'CAAA' or 'CT
qseq2=seqrcomplement(qseq1);
plen = length(qseq1);
minreplen=12; % 12 indicates (CA)6 or (CAAA)3
num_cl = length(cell_line);

num_reppeaks = zeros(num_cl,1);
mean_replen = zeros(num_cl,1);
max_replength = zeros(num_cl,1);
curcltable = cell(num_cl,1);

all_dist_reptocenter = [];
all_dist_bestmstocenter = [];
all_dist_bestmstorep = [];

for cl_idx = 1:num_cl

    ip_desc=cell_line{cl_idx};
    cd(ip_desc);
    load('peakdata_5000TLpeaks_sttpeak0.mat');
    cd ..;
    [d1,p1] = cellfun(@(x) longestRepeat(x,qseq1),truepeaks.seq,'UniformOutput',true);
    [d2,p2] = cellfun(@(x) longestRepeat(x,qseq2),truepeaks.seq,'UniformOutput',true);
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
    % curcltable{cl_idx}=table();

    %% Add minseq info to table
    num_hitpeaks = length(peak_ind);
    bestmstable = table([],{},[],[],[],[],[],'VariableNames', {'bestmsi', 'mss', 'msbi','msloc','rel_msloc','msdistcen','msdistrepeat'});
    cd(ip_desc);
    load('hitdatawithPWM_5000TLpeaks_sttpeak0.mat');
    cd ..;
    
    bestms_ind = zeros(num_hitpeaks,1);
    bestms_seq = cell(num_hitpeaks,1);
    bestms_bi = zeros(num_hitpeaks,1);
    bestms_loc = zeros(num_hitpeaks,1);
    dist_bestmstocenter = zeros(num_hitpeaks,1);
    peak_score = truepeaks.plog10p(peak_ind);
    peak_len = truepeaks.len(peak_ind);
    dist_bestmstorep = zeros(num_hitpeaks,1);

    for i = 1:num_hitpeaks
        curpeakind = peak_ind(i);
        curpeak = truepeaks.seq{curpeakind};
        curpeaklen = length(curpeak);
        % curpeak_repeatloc = hitpeaks{cl_idx}.hitpos(i);
        % curpeaklen = length(curpeak{1});
        [~,tempmi,tempmsloc] = find(findmatfull(curpeakind,:));
        if ~isempty(tempmsloc)
            bestms_ind(i)=tempmi(1);
            bestms_seq{i} = minseq.mseq(bestms_ind(i));
            bestms_bi(i) = minseq.bi(bestms_ind(i));
            bestms_loc(i)=tempmsloc(1);
            dist_bestmstocenter(i) = abs(bestms_loc(i)-peak_center(i));
            if abs(bestms_loc(i)-rep_loc(i)) <= (rep_len(i))/2 % If MinSeq center lies within the repeat region
                dist_bestmstorep(i) = 0;
            else % If MinSeq center lies outside the repeat region, measure distance from MinSeq center to either end of repeat
                dist_bestmstorep(i) = min(abs([rep_loc(i)-(rep_len(i))/2-bestms_loc(i),rep_loc(i)+(rep_len(i))/2-bestms_loc(i)]));
            end
        end
    end
    % dist_bestmstorep = abs(bestms_loc-rep_loc); % Old logic: Center of minseq to center of repeat
    
    curcltable{cl_idx}=table(peak_ind,peak_score,peak_len,rep_len,rep_loc,bestms_ind,...
        bestms_seq,bestms_bi,bestms_loc,dist_reptocenter,dist_bestmstocenter,dist_bestmstorep);

    all_dist_reptocenter = [all_dist_reptocenter; dist_reptocenter];
    all_dist_bestmstocenter = [all_dist_bestmstocenter; dist_bestmstocenter];
    all_dist_bestmstorep = [all_dist_bestmstorep; dist_bestmstorep];

    %% Plot stuff
    figure;
    subplot(3,1,1);
    histogram(dist_reptocenter,20);
    title('distance of repeat to center');

    subplot(3,1,2);
    histogram(dist_bestmstocenter,20);
    title('distance of best minseq to center');

    subplot(3,1,3);
    histogram(dist_bestmstorep,20);
    title('distance of best minseq to repeat');

end

reptable=table(cell_line,num_reppeaks,mean_replen,max_replength,curcltable);

%% Plot of all peaks across all cell lines

    figure;
    histogram(all_dist_reptocenter,20);
    title(strcat('Distance of ',qseq1,' repeats to center'));

    figure;
    histogram(all_dist_bestmstocenter,20);
    title('Distance of best minseq to center');

    figure;
    histogram(all_dist_bestmstorep,20);
    title('Distance of best minseq to repeat');
