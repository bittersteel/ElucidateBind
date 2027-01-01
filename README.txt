Assumed directory structure: Each set of peaks (cell-line) has its own directory.

Over view of 'Elucidate Bind':

STEP 1:
Run 'p0_parse_peaks.m' locally by changing the inputs in 'ip_desc_list' variable.  
This parses the peak file and adds the sequence to it. 
(NOTE this requires the GRCh38 genome to be saved in the same folder).
Make sure the genome version is correct both in 'p0' and in 'get_seq_chr1.m'
The above will generate a file 'peakdata*.mat', which is the input to the next step.

STEP 2:
Run p1_get_hitdata.m to generate binary presence matrices, a key component of our pipeline.
These are used to visualize TF binding profile in a cell line.

STEP 3 ('Annotate Peaks'):
Use the matrices from above as inputs to run p2_solveLP_annopeaks.m
This categorizes peaks as MinSeq-annotated and MinSeq-deficient.
ROC plots explaining peaks with just MinSeqs obtained from these results.

STEP 4 ('Find Essential MinSeqs' and 'Find Interacting TFs'):
Run p3a_solveLP_essentialminseqs.m and p3b_solveLP_pwmfeatures using previous step outputs.
Obtain an essential set of features to explain binding in cell-line.
Consists of a mix of essential MinSeqs and essential interacting factor motifs.
