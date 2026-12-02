%% Stage04_epoch
% Includes timing_qc_fail target marks but records their flags in the manifest.

clearvars; clc;
addpath(fileparts(mfilename('fullpath')));
cfg=Stage045Utils.settings(eeg_pipeline_config()); s=cfg.s04;
EEGPipelineUtils.init(cfg,s.inputDir,{s.outputDir,s.logDir}, ...
    {'pop_loadset','pop_epoch','pop_select','pop_saveset'});
files=EEGPipelineUtils.inputFiles(s.inputDir,s.pattern,cfg.maxFiles);
records=struct([]); summaryFile=fullfile(s.logDir, ...
    ['stage04_summary_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
for k=1:numel(files)
    source=fullfile(files(k).folder,files(k).name);
    [~,stem]=fileparts(files(k).name);
    id=EEGPipelineUtils.subjectId(stem,s.inputSuffix);
    task=EEGPipelineUtils.taskInfo(id,cfg); window=[-0.2 1.0];
    outStem=[id s.outputSuffix]; logFile=fullfile(s.logDir,[outStem '.txt']);
    manifestFile=fullfile(s.logDir,[id '_s04_epoch_manifest.csv']);
    manifestMat=fullfile(s.logDir,[id '_s04_epoch_manifest.mat']);
    row=struct('subject_id',id,'target_events',NaN,'epochs_saved',NaN, ...
        'incomplete_epochs',NaN,'status','running','error','','finished_at','');
    try
        if cfg.skipCompleted && EEGPipelineUtils.completeSet(s.outputDir,outStem)
            existing=pop_loadset('filename',[outStem '.set'],'filepath',s.outputDir,'loadmode','info');
            assert(isfield(existing.etc.preprocessing.stage04,'protocol') && ...
                strcmp(existing.etc.preprocessing.stage04.protocol,cfg.s05.protocol), ...
                'Existing Stage04 is incompatible; archive it before rerunning.');
            assert(isfile(manifestFile) && isfile(manifestMat),'Missing Stage04 manifest.');
            row.status='skipped_existing';
        else
            if ~cfg.overwrite
                assert(~isfile(fullfile(s.outputDir,[outStem '.set'])) && ...
                    ~isfile(fullfile(s.outputDir,[outStem '.fdt'])), ...
                    'Partial/existing Stage04 output found; archive before rerunning.');
            end
            EEG=pop_loadset('filename',files(k).name,'filepath',files(k).folder,'loadmode','all');
            EEG=eeg_checkset(EEG,'eventconsistency');
            assert(EEG.srate==512 && EEG.trials==1,'Stage04 needs continuous 512-Hz data.');
            assert(isfield(EEG.etc,'preprocessing') && isfield(EEG.etc.preprocessing,'stage03'), ...
                'Missing Stage03 provenance.');
            [EEG,M,P]=Stage045Utils.manifest(EEG,id,source);
            reasons=Stage045Utils.structuralReasons(EEG,M.original_latency,window);
            eligible=M.event_index(reasons=="");
            if isempty(eligible)
                M.exclusion_reason=reasons; writetable(M,manifestFile);
                save(manifestMat,'M','P','window','-v7.3');
                error('All target epochs cross boundaries or recording limits; see manifest.');
            end
            [EEG,accepted]=Stage045Utils.epoch(EEG,eligible,window);
            [found,pos]=ismember(accepted,M.event_uid); assert(all(found),'Unexpected lock UID.');
            M.kept(pos)=true; M.epoch_index(pos)=(1:numel(pos))';
            M.exclusion_reason=reasons;
            M.exclusion_reason(~M.kept & M.exclusion_reason=="")="incomplete_rejected_by_pop_epoch";
            M.exclusion_reason(M.kept)="";
            kept=M(pos,:); % order exactly matches the saved EEG epochs
            EEG.etc.preprocessing.stage04=struct('protocol',cfg.s05.protocol, ...
                'task_number',task.number,'task_name',task.name, ...
                'lock_events',{{'1','2','3','4','11','12','13','14'}}, ...
                'epoch_sec',window,'baseline_requested_ms',[-200 0], ...
                'baseline_applied',false,'baseline_applied_ms',[], ...
                'timing_qc_policy','retain_flagged_target_events', ...
                'epoch_manifest',table2struct(kept),'source_identity',P, ...
                'manifest_csv',manifestFile,'completed_at',datestr(now,31));
            writetable(M,manifestFile); save(manifestMat,'M','P','window','-v7.3');
            EEG=EEGPipelineUtils.saveSet(EEG,s.outputDir,outStem,cfg.overwrite);
            row.target_events=height(M); row.epochs_saved=EEG.trials;
            row.incomplete_epochs=nnz(~M.kept); row.status='success';
            EEGPipelineUtils.log(logFile,'SUCCESS | epochs=%d | excluded=%d | baseline=false', ...
                EEG.trials,nnz(~M.kept));
        end
    catch ME
        row.status='failed'; row.error=ME.message;
        EEGPipelineUtils.log(logFile,'FAILED | %s',ME.message);
        if cfg.stopOnError
            row.finished_at=datestr(now,31); records=EEGPipelineUtils.addRecord(records,row);
            EEGPipelineUtils.writeSummary(records,summaryFile); rethrow(ME)
        end
    end
    row.finished_at=datestr(now,31); records=EEGPipelineUtils.addRecord(records,row);
    EEGPipelineUtils.writeSummary(records,summaryFile); clear EEG existing
end
fprintf('Stage04 complete: %s\n',summaryFile);
