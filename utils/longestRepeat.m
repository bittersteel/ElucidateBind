function [maxlenrepeat, posrepeat] = longestRepeat(targetsequence,pattern)
%% Find maximum length and position of longest repeat of query in sequence 

    % Ensure the input is a character array
    if ~ischar(targetsequence)
        error('Input must be a character array.');
    end
    % plen = length(pattern);
    % Find all occurrences of "CA" repeats
    pattern = strcat('(',pattern,')+');
    [matches, stt_ind, end_ind] = regexp(targetsequence, pattern, 'match');
    
    % If no matches are found, the longest repeat length is 0
    if isempty(matches)
        maxlenrepeat = 0;
        posrepeat = 0;
        return;
    end
    
    % Calculate the length of each match and find the maximum
    [maxlenrepeat,posi] = max(cellfun(@(x) length(x), matches)); % Divide by 2 since "CA" is 2 characters
    posrepeat = floor((stt_ind(posi) + end_ind(posi))/2);
end
