function [stopresult,win_step_num] = inhibition_data_phase_precession(data,reactiontime,forcethres, win_width, win_tril_step)
phase_timing_rt = [reactiontime data(:,1:5)];
% determine stop times & RT's
stop_lg = data(:,2)==50;
data = data(stop_lg,:);
data_cpy(:,:) = data(:,:);
stop_rt = phase_timing_rt(:,3)==50;
stop_rt_all = phase_timing_rt(stop_rt,:);
forcestop = data(:,[3 4 5 11]);
stop_force_rt = [stop_rt_all(:,[1 2 4]) forcestop(:,2:4)];
stop_force_rt_cpy = stop_force_rt;


win_step_num = floor((length(data_cpy)- win_width)/win_tril_step);

for i = 1:win_step_num
    data = [];
    data = data_cpy((i-1)*win_tril_step+1:(i-1)*win_tril_step+win_width,:);
    data_cpy2 = data;
    stop_force_rt = stop_force_rt_cpy((i-1)*win_tril_step+1:(i-1)*win_tril_step+win_width,:);
    stop_force_rt_cpy2 = stop_force_rt;
    
    for phase = 1:4
        phase_lg = data_cpy2(:,4)== phase;
        data = data_cpy2(phase_lg, :);     
        stop_force_rt = stop_force_rt_cpy2(phase_lg,:);
        % divide successful stop and unsuccessful stop for RT and Force
        stop_rt_ss = stop_force_rt(:,1) == 1;
        stop_rt_sf = stop_force_rt(:,1)~= 1;
        stop_force_rt_sf = stop_force_rt(stop_rt_sf,:);
        stop_force_rt_ss = stop_force_rt(stop_rt_ss,:);
        
        nmbr_stop = length(stop_force_rt);
        nmbr_stop_succ = length(stop_force_rt_ss);
        algorithm(i,phase) = (nmbr_stop_succ/nmbr_stop)*100;
        
        % force during stopping
        peak_force_stop = data(:,11);
        peak_force_stop_ss = peak_force_stop(stop_rt_ss);
        peak_force_stop_sf = peak_force_stop(stop_rt_sf);
        
        norm_force_stop_ss =  peak_force_stop_ss/forcethres;
        
        prop_force_stop = data(:,7);
        prop_force_stop_ss = prop_force_stop(stop_rt_ss);
        prop_force_stop_sf = prop_force_stop(stop_rt_sf);
        
        peak_force_rate_stop = data(:,12);
        peak_force_rate_stop_ss = peak_force_rate_stop(stop_rt_ss);
        peak_force_rate_stop_sf = peak_force_rate_stop(stop_rt_sf);
        
        onset_force_stop = data(:,8);
        onset_force_stop_ss = onset_force_stop(stop_rt_ss);
        onset_force_stop_sf = onset_force_stop(stop_rt_sf);
        
        timetopeak_stop = data(:,9);
        timetopeak_stop_ss = timetopeak_stop(stop_rt_ss);
        timetopeak_stop_sf = timetopeak_stop(stop_rt_sf);
        
        int_force_stop = data(:,10);
        int_force_stop_ss = int_force_stop(stop_rt_ss);
        int_force_stop_sf = int_force_stop(stop_rt_sf);
        
        error_sf = (stop_force_rt_sf(:,1)>=990 | stop_force_rt_sf(:,1)<400);
        errors_removed_sf = logical(abs(error_sf-1));
        stop_rt_sf_err = stop_force_rt_sf(errors_removed_sf);
        
        peak_force_stop_sf_err = peak_force_stop_sf(errors_removed_sf);
        peak_force_rate_stop_sf_err = peak_force_rate_stop_sf(errors_removed_sf);
        onset_force_stop_sf_err = onset_force_stop_sf(errors_removed_sf);
        timetopeak_stop_sf_err = timetopeak_stop_sf(errors_removed_sf);
        int_force_stop_sf_err = int_force_stop_sf(errors_removed_sf);
        
        exclude=(peak_force_stop_sf_err>(nanmean(peak_force_stop_sf_err,1)+(2.5*std(peak_force_stop_sf_err(~isnan(peak_force_stop_sf_err)))))|peak_force_stop_sf_err<(nanmean(peak_force_stop_sf_err,1)-(2.5*std(peak_force_stop_sf_err(~isnan(peak_force_stop_sf_err))))));
        outliers_removed = logical(abs(exclude-1));
        peak_force_stop_sf_err_excl = peak_force_stop_sf_err(outliers_removed);
        
        exclude=(peak_force_rate_stop_sf_err>(nanmean(peak_force_rate_stop_sf_err,1)+(2.5*std(peak_force_rate_stop_sf_err(~isnan(peak_force_rate_stop_sf_err)))))|peak_force_rate_stop_sf_err<(nanmean(peak_force_rate_stop_sf_err,1)-(2.5*std(peak_force_rate_stop_sf_err(~isnan(peak_force_rate_stop_sf_err))))));
        outliers_removed = logical(abs(exclude-1));
        peak_force_rate_stop_sf_err_excl = peak_force_rate_stop_sf_err(outliers_removed);
        
        exclude=(onset_force_stop_sf_err>(nanmean(onset_force_stop_sf_err,1)+(2.5*std(onset_force_stop_sf_err(~isnan(onset_force_stop_sf_err)))))|onset_force_stop_sf_err<(nanmean(onset_force_stop_sf_err,1)-(2.5*std(onset_force_stop_sf_err(~isnan(onset_force_stop_sf_err))))));
        outliers_removed = logical(abs(exclude-1));
        onset_force_stop_sf_err_excl = onset_force_stop_sf_err(outliers_removed);
        
        exclude=(peak_force_stop_ss>(nanmean(peak_force_stop_ss,1)+(2.5*std(peak_force_stop_ss(~isnan(peak_force_stop_ss)))))|peak_force_stop_ss<(nanmean(peak_force_stop_ss,1)-(2.5*std(peak_force_stop_ss(~isnan(peak_force_stop_ss))))));
        outliers_removed = logical(abs(exclude-1));
        peak_force_stop_ss_excl = peak_force_stop_ss(outliers_removed);
        
        exclude=(norm_force_stop_ss>(nanmean(norm_force_stop_ss,1)+(2.5*std(norm_force_stop_ss(~isnan(norm_force_stop_ss)))))|norm_force_stop_ss<(nanmean(norm_force_stop_ss,1)-(2.5*std(norm_force_stop_ss(~isnan(norm_force_stop_ss))))));
        outliers_removed = logical(abs(exclude-1));
        norm_force_stop_ss_excl = norm_force_stop_ss(outliers_removed);
        
        exclude=(peak_force_rate_stop_ss>(nanmean(peak_force_rate_stop_ss,1)+(2.5*std(peak_force_rate_stop_ss(~isnan(peak_force_rate_stop_ss)))))|peak_force_rate_stop_ss<(nanmean(peak_force_rate_stop_ss,1)-(2.5*std(peak_force_rate_stop_ss(~isnan(peak_force_rate_stop_ss))))));
        outliers_removed = logical(abs(exclude-1));
        peak_force_rate_stop_ss_excl = peak_force_rate_stop_ss(outliers_removed);
        
        exclude=(onset_force_stop_ss>(nanmean(onset_force_stop_ss,1)+(2.5*std(onset_force_stop_ss(~isnan(onset_force_stop_ss)))))|onset_force_stop_ss<(nanmean(onset_force_stop_ss,1)-(2.5*std(onset_force_stop_ss(~isnan(onset_force_stop_ss))))));
        outliers_removed = logical(abs(exclude-1));
        onset_force_stop_ss_excl = onset_force_stop_ss(outliers_removed);
        
        exclude=(timetopeak_stop_sf_err>(nanmean(timetopeak_stop_sf_err,1)+(2.5*std(timetopeak_stop_sf_err(~isnan(timetopeak_stop_sf_err)))))|timetopeak_stop_sf_err<(nanmean(timetopeak_stop_sf_err,1)-(2.5*std(timetopeak_stop_sf_err(~isnan(timetopeak_stop_sf_err))))));
        outliers_removed = logical(abs(exclude-1));
        timetopeak_stop_sf_err_excl = timetopeak_stop_sf_err(outliers_removed);
        
        exclude=(int_force_stop_sf_err>(nanmean(int_force_stop_sf_err,1)+(2.5*std(int_force_stop_sf_err(~isnan(int_force_stop_sf_err)))))|int_force_stop_sf_err<(nanmean(int_force_stop_sf_err,1)-(2.5*std(int_force_stop_sf_err(~isnan(int_force_stop_sf_err))))));
        outliers_removed = logical(abs(exclude-1));
        int_force_stop_sf_err_excl = int_force_stop_sf_err(outliers_removed);
        
        exclude=(timetopeak_stop_ss>(nanmean(timetopeak_stop_ss,1)+(2.5*std(timetopeak_stop_ss(~isnan(timetopeak_stop_ss)))))|timetopeak_stop_ss<(nanmean(timetopeak_stop_ss,1)-(2.5*std(timetopeak_stop_ss(~isnan(timetopeak_stop_ss))))));
        outliers_removed = logical(abs(exclude-1));
        timetopeak_stop_ss_excl = timetopeak_stop_ss(outliers_removed);
        
        exclude=(int_force_stop_ss>(nanmean(int_force_stop_ss,1)+(2.5*std(int_force_stop_ss(~isnan(int_force_stop_ss)))))|int_force_stop_ss<(nanmean(int_force_stop_ss,1)-(2.5*std(int_force_stop_ss(~isnan(int_force_stop_ss))))));
        outliers_removed = logical(abs(exclude-1));
        int_force_stop_ss_excl = int_force_stop_ss(outliers_removed);
        
        % % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % % %%% MAKE EXCEL SHEET RESULTS STIM %%%%%%%%%%%
        % % %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        mean_RTsf(i,phase) = nanmean(stop_rt_sf_err,1);
        mean_RTsf_incl_err(i,phase) = nanmedian(stop_force_rt_sf(:,1),1);
        mean_peak_force_ss(i,phase) = nanmedian(peak_force_stop_ss_excl,1); % median value
        mean_peak_force_sf(i,phase) = nanmedian(peak_force_stop_sf_err_excl,1); % update 14042023
        mean_peak_force_stop(i,phase) = nanmedian([peak_force_stop_ss_excl;peak_force_stop_sf_err_excl],1); % update 14042023
        norm_peak_force_ss(i,phase) = nanmedian(norm_force_stop_ss_excl,1);
        prop_resp_ss(i,phase) = (1-(sum(isnan(prop_force_stop_ss))/length(prop_force_stop_ss)))*100;
        mean_peak_force_rate_ss(i,phase) = nanmedian(peak_force_rate_stop_ss_excl,1);
        mean_peak_force_rate_sf(i,phase) = nanmedian(peak_force_rate_stop_sf_err_excl,1);
        mean_peak_force_rate_stop(i,phase) = nanmedian([peak_force_rate_stop_ss_excl;peak_force_rate_stop_sf_err_excl],1);
        mean_onset_force_ss(i,phase) = nanmedian(onset_force_stop_ss_excl,1);
        mean_timetopeak_ss(i,phase) = nanmedian(timetopeak_stop_ss_excl,1);
        mean_int_force_ss(i,phase) = nanmedian(int_force_stop_ss_excl,1);
    end
    
    %% %%%%% WRITE DATA TO FILE %%%%%%%%%%%
    % export Go trial results
end
    stopresult = {algorithm,mean_RTsf mean_RTsf_incl_err mean_peak_force_ss prop_resp_ss mean_peak_force_rate_ss mean_onset_force_ss mean_timetopeak_ss mean_int_force_ss norm_peak_force_ss mean_peak_force_sf mean_peak_force_rate_sf mean_peak_force_stop mean_peak_force_rate_stop};
end