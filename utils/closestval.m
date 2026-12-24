function y = closestval(x,m)
%% Find closest value to m in array x
    [~,iclosest]=min(abs(x-m));
    y=x(iclosest);
end