function opstr = standardizechr(ipstr)
%% Standarddize the format of chromosome naming

    if ~isempty(str2num(ipstr))
        opstr=num2str(str2num(ipstr),'%02d');
    else
        opstr=ipstr;
    end
end