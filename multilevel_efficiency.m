function [E,E_indiv] = multilevel_efficiency(FC,thres_list)
arguments
    FC double
    thres_list double
end

n = size(FC,1);
FC(1:n+1:end) = nan;
 
ML_efficiency = nan(n,numel(thres_list));
E_indiv = nan(n,1);

for threshold = 1:numel(thres_list)
    d = (1./(distance_bin(FC>thres_list(threshold))));
    d(1:n+1:end) = nan;
    ML_efficiency(:,threshold) = mean(d,'omitnan');
end

for i = 1:n
    E_indiv(i) = trapz(thres_list,ML_efficiency(i,:));
end

E = mean(E_indiv);

end

