clear;clc;

bp=[0.01 0.20];
TR=0.7;
dim=[91 109 91];
voxelsize=2;
tem=single(zeros(dim));
brain_index=load_nii('./Mask/labels_Neuromorphometrics_2mm.nii');
brain_index=double(brain_index.img);
brain_index=reshape(brain_index,[91*109*91 1]);
brain_index=find(brain_index>0);
brain_map=single(zeros(dim));
brain_map(brain_index)=1;
SYN_1=zeros(dim);
SYN_id_1=zeros(length(brain_index),1);
HCPdata_dir='./data/';
output_dir='./result/';
neigh_num=5.^3;

%% Loading group-level functional neighborhoods; due to the large data size, please contact us via email for access (Email:guosixuan479@163.com).
load(['./FC_Neighborhood_Parameters/nei_ind_and_w_matrix_sum_cosine_sim_funcmat_819_maxk_',num2str(neigh_num),'_cenw.mat']);

sublist=dir([HCPdata_dir]);
for m=3:length(sublist)

%% Our analysis incorporates fMRI data from two phase-encoding directions.    
data_nii=load_nii([HCPdata_dir,sublist(m).name,'/',sublist(m).name,'_task-rest_run-2_space-MNI152NLin6Asym_desc-smoothAROMAnonaggr_bold.nii.gz']);
S_voi_LR=double(data_nii.img(:,:,:,6:end));
[N1,N2,N3,N4]=size(S_voi_LR);
S_voi_LR=reshape(S_voi_LR,[N1*N2*N3 N4]);
S_voi_LR=S_voi_LR(:,:)';

%% Data preprocessing included band-pass filtering and normalization.
S_voi_LR=detrend(S_voi_LR,1);
S_voi_LR=bandpass(S_voi_LR,bp,1/TR);
mean_voi=mean(S_voi_LR);
S_voi_LR=S_voi_LR-repmat(mean_voi,N4,1);
std_voi=std(S_voi_LR);
std_voi(std_voi==0)=1;
S_voi_LR=S_voi_LR./repmat(std_voi,N4,1);


data_nii=load_nii([HCPdata_dir,sublist(m).name,'/',sublist(m).name,'_task-rest_run-1_space-MNI152NLin6Asym_desc-smoothAROMAnonaggr_bold.nii.gz']);
S_voi_RL=double(data_nii.img(:,:,:,6:end));
[N1,N2,N3,N4]=size(S_voi_RL);
S_voi_RL=reshape(S_voi_RL,[N1*N2*N3 N4]);
S_voi_RL=S_voi_RL(:,:)';
S_voi_RL=detrend(S_voi_RL,1);  
S_voi_RL=bandpass(S_voi_RL,bp,1/TR);
mean_voi=mean(S_voi_RL);
S_voi_RL=S_voi_RL-repmat(mean_voi,N4,1);
std_voi=std(S_voi_RL);
std_voi(std_voi==0)=1;
S_voi_RL=S_voi_RL./repmat(std_voi,N4,1);


S_voi=[S_voi_LR;S_voi_RL];
[Nt N]=size(S_voi);
std_voi=std(S_voi);
std_voi(std_voi==0)=1;
S_voi=single(S_voi./repmat(std_voi,Nt,1));

parfor ind=1:length(brain_index)
    nei_ind = nei_ind_sum(:,ind); %get the index of neighborhoods
    nei_w = nei_w_sum(:,ind); % get the weights of neighborhoods
    S_n=S_voi(:,nei_ind);
    mat_w=repmat(nei_w',size(S_n,1),1); 
    S_n=S_n.*mat_w;
    cor=S_n'*S_n;
    SYN_id_1(ind)=(svds(double(cor),1))/(size(S_n,1)-1);
end

SYN_1(brain_index)=SYN_id_1;
bc=load_nii('./Mask/labels_Neuromorphometrics_2mm.nii');
bc.img=bc.img.*0;
bc.img(:,:,:)=SYN_1;
result_dir=[output_dir,sublist(m).name];
if ~exist(result_dir)
    mkdir(result_dir);
end
f_name=[result_dir,'/SYN_remove5p_detrend_1_bandpass_001_020_cosine_sim_funcmat_819_maxk_',num2str(neigh_num)];
save_nii(bc,[f_name,'.nii']);
end


