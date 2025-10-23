%% FC matrix construction
 
folderlist = dir('PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/sub-*');
folderlist = folderlist(1:2:end); % Extract only folders

LOR_time = [1160
1385
1573
1010
898
1385
1085
1310
1573
898
485
2248
1010
1573
898
1985
1310
1310
1310
635
1573
1010
485
1385
1835
1010
];

ROR_time = [673
410
935
673
935
1348
673
1535
1460
2270
2135
1760
1535
2270
1348
2023
1160
2270
2023
2270
2023
1348
1760
2270
2270
785
];

FC = nan(446,446,26,7);

for i = 1:26
    A = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-rest_run-1_space-MNI152NLin2009cAsym_seg-4S456Parcels_stat-mean_timeseries.tsv",'FileType','text');
    B = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-rest_run-1_motion.tsv",'FileType','text');
    FC(:,:,i,1) = corr(A(B(:,8)<0.8,1:446));
end

for i = 1:26
    A = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-1_space-MNI152NLin2009cAsym_seg-4S456Parcels_stat-mean_timeseries.tsv",'FileType','text');
    B = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-1_motion.tsv",'FileType','text');
    FC(:,:,i,2) = corr(A(B(:,8)<0.8,1:446));
end

for i = 1:26
    FC_tmp = nan(446,446,3);
    A = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-2_space-MNI152NLin2009cAsym_seg-4S456Parcels_stat-mean_timeseries.tsv",'FileType','text');
    C = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-2_motion.tsv",'FileType','text');
    B = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-3_space-MNI152NLin2009cAsym_seg-4S456Parcels_stat-mean_timeseries.tsv",'FileType','text');
    D = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-3_motion.tsv",'FileType','text');
    E = A(1:LOR_time(i),1:446);
    E = E(C(1:LOR_time(i),8)<0.8,:);
    FC_tmp(:,:,1) = corr(E);
    if i ~= 25
        E = [A(LOR_time(i)+375:2270,1:446); B(1:ROR_time(i)-375,1:446)];
        F = [C(LOR_time(i)+375:2270,8); D(1:ROR_time(i)-375,8)];
        E = E(F<0.8,:);
        FC_tmp(:,:,2) = corr(E);
        E = B(ROR_time(i)+1:end,1:446);
        E = E(D(ROR_time(i)+1:end,8)<0.8,:);
        if numel(E)
            FC_tmp(:,:,3) = corr(E);
        end
    else
        E = [A(LOR_time(i)+375:2270,1:446); B(:,1:446)];
        F = [C(LOR_time(i)+375:2270,8); D(:,8)];
        E = E(F<0.8,:);
        FC_tmp(:,:,2) = corr(E);
    end
    FC(:,:,i,3:5) = FC_tmp;
end

for i = 1:26
    try
        A = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-4_space-MNI152NLin2009cAsym_seg-4S456Parcels_stat-mean_timeseries.tsv",'FileType','text');
        B = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-imagery_run-4_motion.tsv",'FileType','text');
        FC(:,:,i,6) = corr(A(B(:,8)<0.8,1:446));
    catch
    end
end

for i = 1:26
    try
        A = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-rest_run-2_space-MNI152NLin2009cAsym_seg-4S456Parcels_stat-mean_timeseries.tsv",'FileType','text');
        B = readmatrix("PATH_TO_DATASET/derivatives/xcp_d_without_GSR_bandpass_output/" + folderlist(i).name + "/func/" + folderlist(i).name + "_task-rest_run-2_motion.tsv",'FileType','text');
        FC(:,:,i,7) = corr(A(B(:,8)<0.8,1:446));
    catch
    end
end

%% Calculate ISD

ISD_tmp = nan(7*26,1);
Integ_tmp = nan(7*26,1);
Segre_tmp = nan(7*26,1);

ISD = nan(26,7);
Integ = nan(26,7);
Segre = nan(26,7);

for ii = 1:7*26
    i = ceil(ii/7);
    j = mod(ii-1,7)+1;
    if ~isnan(FC(1,2,i,j))
        [ISD_tmp(ii),Integ_tmp(ii),Segre_tmp(ii)] = ISD_calculation(FC(:,:,i,j));
    end
end

for ii = 1:7*26
    i = ceil(ii/7);
    j = mod(ii-1,7)+1;
    ISD(i,j) = ISD_tmp(ii);
    Integ(i,j) = Integ_tmp(ii);
    Segre(i,j) = Segre_tmp(ii);
end