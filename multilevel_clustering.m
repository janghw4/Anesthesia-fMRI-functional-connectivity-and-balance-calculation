function [C, C_indiv] = multilevel_clustering(FC,thres_list)
arguments
    FC double
    thres_list double
end

n = size(FC,1);
FC(1:n+1:end) = nan;

ML_clustering = nan(n,numel(thres_list));
C_indiv = nan(n,1);

for threshold = 1:numel(thres_list)
    ML_clustering(:,threshold) = clustering_coef_bu_fast(FC>thres_list(threshold));
end
for i = 1:n
    C_indiv(i) = trapz(thres_list,ML_clustering(i,:));
end

C = mean(C_indiv);

end

