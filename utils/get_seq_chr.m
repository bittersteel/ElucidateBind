function A=get_seq_chr(chr,strtx,stopx)
%% Function to parse sequence from chromosomal coordinates

fid=fopen(['./hg38/chr' chr '.fa']);
fgetl(fid); % TO SKIP FIRST LINE
seek_to=floor((strtx-1)/50)*51+rem(strtx-1,50);
num_new_line=floor((stopx-1)/50)-floor((strtx-1)/50);
read_len=stopx-strtx+1+num_new_line;
fseek(fid,seek_to,0);
A = fread(fid,read_len,'uint8=>char');
fclose(fid);
A=upper(regexprep(A','\n',''));
end