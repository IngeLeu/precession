close all;
clear all;
clc;
warning off;

%% phase_precession_permTest.m

% Input files:
% 1. subjects folders name are "Pxx_sx"
% 2. subjects folders include:
%         1). "result_inputfile_final_v3_blok1_Pxx_sx.run
%             "result_inputfile_final_v3_blok2_Pxx_sx.run
%             "result_inputfile_final_v3_blok3_Pxx_sx.run
%             "result_inputfile_final_v3_blok4_Pxx_sx.run
%         2). "Pxx_sx_phase_stop_RT.mat"
%         3). "results_mvf_Pxx_sx_force_phase.mat"
% 3. set path into 'Dir' which includes folders of each subject(session)
% 4. put 'input_allblocks.mat' into path 'Dir';

% Output files:
% 1. "result_p.mat": Individual Rsq and p value
% 2. "result_fit.mat": Individual fit curve


%% ==============================================================
%    directories and analysis settings
%   (!!!old phases only)
%===============================================================
addpath 'D:\Code\Behav_Force\Scripts(For Fitness Old)'
Dir = ['D:\Code\Behav_Force\Data\'];
savepath = string(append(Dir, 'result\'));

subjectsOld = {'P1','P2','P3','P4','P5','P6','P7','P8','P9','P10',...
    'P11','P12','P13','P15_s1','P16_s1','P17_s1','P20_s1', 'P21_s1',...
    'P22_s2', 'P23_s1', 'P24_s1', 'P25_s2', 'P26_s2', 'P27_s1',...
    'P28_s2', 'P29_s1', 'P31_s1', 'P32_s2','P33_s2'};
% win_width = 100; % Wischnewski et al., 2024: sliding window length: 55 trials, 20 steps of 5 trials
win_width     = 100; % for v2
win_tril_step = 9; % Step length
permNum       = 2000; % randomize number
waitbarNum    = 1./(length(subjectsOld)*permNum);
percount      = 1;
locRand       = 4; % all labels would present in x stop trials

Plotmode      = 1; % Group plot
IndPlot       = 0; % Plot individually
avgblc        = 0; % Average blocks
stoponly      = 0;
Zscoring      = 0;
if stoponly == 1
    ObservedLabel = {'Peak force stop(N)' 'Peak force rate stop (N/s)' 'onset force (N)' 'Time to peak (ms)','integrate force (N)'};
    ObservedTitle = {'Peak force stop' 'Peak force rate stop' 'Onset force' 'Time to peak','integrate force'};
else
    ObservedLabel = {'RTsf (ms)' 'Peak force ss (N)' 'Peak force rate ss (N/s)' 'peak force sf (N)' 'peak force rate sf (N/s)' 'Peak force stop(N)' 'Peak force rate stop (N/s)'};
    ObservedTitle = {'RTsf' 'Peak force ss' 'Peak force rate ss' 'peak force sf','peak force rate sf', 'Peak force all', 'Peak force rate'};
end
colorCodes = {'#ffffff','#e6f2ff','#cce6ff','#b3d9ff','#99ccff','#80bfff','#66b3ff','#4da6ff','#3399ff','#1a8cff','#0080ff','#0073e6','#0066cc','#0059b3','#004080','#003366','#00264d','#001a33','#000d1a','#000000','#D3D358','#D7D74F','#DCDC46','#E0E03E','#E5E535','#E9E92C','#EDED23','#F2F21A','#F6F612','#FBFB09','#FFFF00'};
%% ==============================================================
%    individual subject analysis: fitting/permutation
%===============================================================
% Combine old phase and new phase
addpath(Dir);
inputO = importdata(fullfile(Dir,'input_allblocks.mat'));
input = inputO(:,1:3); % input = [Go/Stop, Stop set time, Phase]

ObservedP = 4;
ObservedLabel(ObservedP)
f = waitbar(0,['wait for processing' string(ObservedTitle(ObservedP))]);
% title(ObservedLabel(ObservedP));
for sb = 1:length(subjectsOld)
    %% ==============================================================
    %    LOAD DATA FILES
    %===============================================================
    subjO = subjectsOld{sb}
    
    % button press file
    cd(append(Dir,subjO));
    files1 = dir(['result_inputfile_final_v3_blok1_',subjO,'.run']);
    files2 = dir(['result_inputfile_final_v3_blok2_',subjO,'.run']);
    files3 = dir(['result_inputfile_final_v3_blok3_',subjO,'.run']);
    files4 = dir(['result_inputfile_final_v3_blok4_',subjO,'.run']);
    results1 = load(files1.name);
    results2 = load(files2.name);
    results3 = load(files3.name);
    results4 = load(files4.name);
    resultsO = vertcat(results1, results2, results3, results4);
    % Input results of force data
    files5 = dir(['results_mvf_',subjO,'_force_phase.mat']);
    peaksO = load(files5.name);
    peaksO.results(cellfun('isempty',peaksO.results)) = {NaN}; % fill empty with NaN
    peaksO = cell2mat(peaksO.results(:,3:8));
    % Input RT
    files6 = dir([subjO,'_phase_stop_RT.mat']);
    reactiontimeO = load(files6.name);
    reactiontimeO = reactiontimeO.rt_rows(:,1);
    results = resultsO;
    peaks = peaksO;
    
    files7 = dir([subjO,'_forcemax.mat']);
    forcemax = load(files7.name);
    forcethresO = forcemax.forcemax(1,1)*(forcemax.forcemax(2,1)/100)*9.81;
    
    % number of trials
    for i = 1:(size(results,1))
        trialnmbr(i) = i*1;
    end
    for i = 1:(size(resultsO,1))
        trialnmbrO(i) = i*1;
    end
    clear input;
    input = inputO(end-size(resultsO,1)+1:end,1:3);
    dataO{sb} = [trialnmbrO',inputO(end-size(resultsO,1)+1:end,1:3), resultsO(:,1:2), peaksO];
    % win_step_num = floor((length(dataO)- win_width)/win_tril_step);
end % end subj  
    %% ==============================================================
    %    GET PARAMETERS
    %===============================================================
    % seperate 4 blocks
    if avgblc ==1
        for i = 1:4
            data{i} = dataO(1+(i-1)*180:180+(i-1)*180,:);
            reactiontime{i} = reactiontimeO(1+(i-1)*180:180+(i-1)*180);
            if stoponly == 1
                [stopresult{i},win_step_num] = inhibition_data_phase_precession_stoponly(data{i},reactiontime{i},forcethresO,win_width,win_tril_step);
            else
                [stopresult{i},win_step_num] = inhibition_data_phase_precession(data{i},reactiontime{i},forcethresO,win_width,win_tril_step);
            end
        end
        dat{sb} = mean(cat(3,stopresult{1}{ObservedP},stopresult{2}{ObservedP},stopresult{3}{ObservedP},stopresult{4}{ObservedP}),3,'omitnan');
    else
        if stoponly == 1
            [stopresult,win_step_num] = inhibition_data_phase_precession_stoponly(dataO,reactiontimeO,forcethresO,win_width,win_tril_step);
            dat{sb} = stopresult{1,ObservedP};
        else
            
            [stopresult,win_step_num] = inhibition_data_phase_precession(dataO,reactiontimeO,forcethresO,win_width,win_tril_step);
            dat{sb} = stopresult{1,ObservedP};
        end
    end
    %% ==============================================================
    %   Circular-linear correlations for individual
    %===============================================================
    [rsq(sb),pval(sb)] = cirlincorr(dat{sb},0,5,'line',colorCodes);
    % hold on;
    %% ==============================================================
    %   Individual permutation test (takes a while)
    %===============================================================
    
    for it = 1:permNum
        waitbar(waitbarNum*percount,f,[string(subjO) string(it)]);
        percount = percount+1;
        % shuffle trial labels (Note: only shuffle stop trials)
        datP = dataO;                 % copy subject data
        reactiontimeP = reactiontimeO;
        forcethresP = forcethresO;
        
%         loc = find(datP(:,2)==50); % select stop trials
%         labels = datP(loc,4); % select phase labels
%         labels = labels(randperm(numel(labels))); % randmize phase labels
%         datP(loc,4) = labels; % replace labels
        
        generate phase-evenly-distributed psudo data
                    loc = find(datP(:,2)==50); % select stop trials
                    labels = datP(loc,4); % select phase labels
                    for k = 1:floor(length(loc)/locRand)
                        labels((k-1)*locRand+1:k*locRand) = randperm(4,locRand);
                    end
                    datP(loc,4) = labels; % replace labels
        
        % save raw permuted trial data for posterity
        permTrials{sb,it} = datP;
    end
%% ==============================================================
%   SAVE INDIVIDUAL RESULTS
%===============================================================
cd(savepath);
filename = append(ObservedTitle(ObservedP), '_pp_raw.mat');
save(string(filename), "permTrials");

filename = append(ObservedTitle(ObservedP), '_pp_dat.mat');
save(string(filename), "dat");

%% ==============================================================
%   GROUP ANALYSIS
%================================================================
cd(savepath)

load('mean peak force sf_pp_dat.mat');
load('mean peak force sf_pp_raw.mat');

for t = 1:size(permTrials,2)
    DI{t} = zeros(size(permTrials{1,1}));
    for s = 1:size(permTrials,1)
        DI{t} = DI{t} + permTrials{s,t};
    end
    DI{t} = DI{t}./s;
end









DVM=[];
if Zscoring
    for i = 1:size(dat,1)
        DV(i,:) = zscore(dat(i,:));
    end
else
    DV = dat;
end
DVM=zeros(size(DV{1}));
for u = 1:length(DV)
    DVM = DVM + DV{u};
end
DVM = DVM./u;

% plot
[RsqM,pvalM] = cirlincorr(DVM,1,3,'dot',colorCodes);
hold on; %

%% ==============================================================
%   permutation
%================================================================
for it = 1:size(permHR,2)
    pDV = permHR(:,it); % extract data from permuted set
    pDVM=zeros(size(pDV{1}));
    for u = 1:length(pDV)
        pDVM = pDVM + pDV{u};
    end
    pDVM = pDVM./u;
    
    % pDVM = cell2mat(pDVM);
    % pDVM(any(isnan(pDVM), 2), :) = [];
    
    % pDV = reshape(pDV,per,length(subjectsOld))'; % change to correct form
    
    if Zscoring
        for i = 1:size(dat,2)
            DV{i} = zscore(dat{i});
        end
    else
        DV = dat;
    end
    % pDVM = mean(pDVM);
    [RsqPM(it),pvalPM(it)] = cirlincorr(pDVM,0,[],[],[]);
end

% results for bootstrapping permutation test; trial-based sh
[PvalG] = permTestResult(RsqM,RsqPM);
title({append(string(ObservedLabel(ObservedP)),',R^2=',string(RsqM),',p=',string(PvalG))});
hold off;
close(f);
%% ==============================================================
%   SAVE GROUP RESULTS
%===============================================================
filename = append(Dir, 'result\', ObservedTitle(ObservedP), '_pp_Grp.mat');
save(string(filename),"pvalM","RsqM",'PvalG');

figname = append(Dir, 'result\', ObservedTitle(ObservedP), '_pp_Grp.fig');
saveas(gcf, string(figname));
