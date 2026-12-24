function maxlen = findmaxreplen(peakseq,repseq)
%% Function that finds the maximum length of repeats of 'repseq' in 'peakseq' 

curlen=0;
maxlen=0;
% baseseq2=seqrcomplement(baseseq1);
c=1;
while c < length(peakseq)
    tt=peakseq(c:c+1);
    compbool=strcmp(tt,repseq);
    if compbool
        c=c+2;
        curlen=curlen+2;
    else
        c=c+1;
        curlen=0;
    end    
    if curlen>maxlen
        maxlen=curlen;
    end        
end

end