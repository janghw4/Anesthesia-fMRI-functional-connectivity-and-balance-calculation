function [ISD,E,C] = ISD_calculation(FC)
arguments
    FC double
end

n = size(FC,1);
FC = FC(~isnan(FC(:,1)),~isnan(FC(:,1)));

[V, D] = eig(FC);
[eigValues, idx] = sort(diag(D), 'descend');
V = V(:, idx);
lambda1 = eigValues(1);
u1 = V(:, 1);
FC_regressed = max(0,FC - lambda1 * (u1 * u1'));

FC(1:n+1:end) = 0;
FC_regressed(1:n+1:end) = 0;
FC = max(0,FC);

thres_list = logspace(-3,0,50);

E_local = multilevel_efficiency(FC,thres_list);
C_local = multilevel_clustering(FC_regressed,thres_list);
ISD_local = E_local - C_local;

ISD = mean(ISD_local);
E = mean(E_local);
C = mean(C_local);

end

