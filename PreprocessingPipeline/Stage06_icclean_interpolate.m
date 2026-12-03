%% Stage06_icclean_interpolate

clearvars; clc;
addpath(fileparts(mfilename('fullpath')));
cfg=eeg_pipeline_config(); s=Stage06_options(cfg);
EEGPipelineUtils.init(cfg,s.inputDir,{s.outputDir,s.logDir,s.reviewDir}, ...
    {'pop_loadset','iclabel','eeg_SASICA','SASICA','pop_subcomp','pop_interp','pop_reref', ...
     'pop_rmbase','pop_rejepoch','pop_select','pop_saveset'});
files=EEGPipelineUtils.inputFiles(s.inputDir,s.pattern,cfg.maxFiles);
records=struct([]);
summaryFile=fullfile(s.logDir, ...
    ['stage06_summary_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);

for k=1:numel(files)
    source=fullfile(files(k).folder,files(k).name);
    [~,stem]=fileparts(files(k).name);
    id=EEGPipelineUtils.subjectId(stem,s.inputSuffix);
    outStem=[id s.outputSuffix]; reviewStem=[id '_s06_iclabel_sasica_review'];
    mastoidStem=[outStem '_with_mastoids'];
    reviewFile=fullfile(s.reviewDir,[id '_s06_ic_sasica_review.csv']);
    trialFile=fullfile(s.logDir,[id '_s06_trials.csv']);
    eventFile=fullfile(s.logDir,[id '_s06_events.csv']);
    logFile=fullfile(s.logDir,[outStem '.txt']);
    row=struct('subject_id',id,'source_file',source,'ica_components',NaN, ...
        'removed_ics','','interpolated_channels','', ...
        'original_epochs',NaN,'rejected_epochs',NaN,'retained_epochs',NaN, ...
        'retained_fraction',NaN,'final_channels',NaN, ...
        'with_mastoids_channels',NaN,'retained_mastoids','', ...
        'scalp_output',fullfile(s.outputDir,[outStem '.set']), ...
        'mastoid_output',fullfile(s.outputDir,[mastoidStem '.set']), ...
        'status','running', ...
        'error','','finished_at','');
    EEGPipelineUtils.log(logFile,'START | source=%s',source);

    if cfg.skipCompleted && EEGPipelineUtils.completeSet(s.outputDir,outStem) && ...
            EEGPipelineUtils.completeSet(s.outputDir,mastoidStem)
        previous=pop_loadset('filename',[outStem '.set'],'filepath',s.outputDir,'loadmode','info');
        incoming=pop_loadset('filename',files(k).name,'filepath',files(k).folder,'loadmode','info');
        old=previous.etc.preprocessing.stage06;
        assert(isfield(old,'protocol') && strcmp(old.protocol,s.protocol) && ...
            isequaln(old.trial_qc_settings,s.trialQC), ...
            'Stage06 settings changed; archive old outputs/reviews before rerunning.');
        assert(isequaln(previous.etc.preprocessing.stage05,incoming.etc.preprocessing.stage05), ...
            'Input ICA changed; archive stale Stage06 outputs/reviews before rerunning.');
        assert(isequaln(old.sasica.requested_settings,s.sasica), ...
            'SASICA settings changed; archive old Stage06 outputs/reviews.');
        decisions=readtable(reviewFile,'TextType','string','VariableNamingRule','preserve');
        decisions=EEGPipelineUtils.removeReviewMetadata(decisions,reviewFile);
        stored=struct2table(old.manual_review,'AsArray',true);
        assert(isequal(double(decisions.component),double(stored.component)) && ...
            isequal(upper(strtrim(string(decisions.decision))),upper(strtrim(string(stored.decision)))), ...
            'IC decisions changed; archive old Stage06 outputs before rerunning.');
        clear previous incoming old decisions stored
        row.status='skipped_existing'; row.finished_at=datestr(now,31);
        records=EEGPipelineUtils.addRecord(records,row);
        EEGPipelineUtils.writeSummary(records,summaryFile); continue
    end

    try
        % Check partial SET/FDT pairs before doing or saving any new work.
        for stemCheck={outStem,mastoidStem}
            hasSet=isfile(fullfile(s.outputDir,[stemCheck{1} '.set']));
            hasFdt=isfile(fullfile(s.outputDir,[stemCheck{1} '.fdt']));
            assert(cfg.overwrite || hasSet==hasFdt, ...
                'Incomplete SET/FDT pair: %s. Archive it before rerunning.',stemCheck{1});
        end
        EEG=pop_loadset('filename',files(k).name,'filepath',files(k).folder, ...
            'loadmode','all');
        EEG=eeg_checkset(EEG,'eventconsistency');
        assert(EEG.srate==s.expectedSrate && EEG.trials>1, ...
            'Stage06 requires epoched 512-Hz Stage05 data.');
        assert(~isempty(EEG.icaweights) && ~isempty(EEG.icasphere) && ...
            ~isempty(EEG.icachansind),'Complete ICA fields are required.');
        assert(isfield(EEG.etc,'preprocessing') && ...
            isfield(EEG.etc.preprocessing,'stage03') && ...
            isfield(EEG.etc.preprocessing,'stage04') && ...
            isfield(EEG.etc.preprocessing,'stage05'), ...
            'Stage03-Stage05 provenance metadata is incomplete.');
        % Auxiliary channels are optional; SASICA enables HEO correlation only if present.
        row.ica_components=size(EEG.icaweights,1);

        %% ICLabel只生成7类概率；仅删除人工在CSV中明确标记REMOVE的IC
        EEG=iclabel(EEG,'default');
        info=EEG.etc.ic_classification.ICLabel;
        assert(size(info.classifications,1)==row.ica_components && ...
            all(isfinite(info.classifications(:))), ...
            'ICLabel returned invalid classifications.');
        [EEG,sasicaTable,sasicaMeta]=run_sasica_review(EEG,s.sasica);
        sasicaFile=fullfile(s.logDir,[id '_s06_sasica_metrics.csv']);
        writetable(sasicaTable,sasicaFile);
        EEG.etc.preprocessing.stage06_sasica=sasicaMeta;
        review=EEGPipelineUtils.icReview( ...
            reviewFile,id,info.classifications,info.classes,sasicaTable);
        if strcmp(review.status,'created')
            EEG.etc.preprocessing.stage06_review_file=reviewFile;
            EEG=EEGPipelineUtils.saveSet(EEG,s.reviewDir,reviewStem,cfg.overwrite);
            row.status='review_created';
            EEGPipelineUtils.log(logFile,'REVIEW_CREATED | %s',reviewFile);
        elseif ~strcmp(review.status,'approved')
            row.status=review.status; row.error=review.message;
            EEGPipelineUtils.log(logFile,'%s | %s', ...
                upper(review.status),review.message);
        else
            removeICs=review.removeComponents;
            if ~isempty(removeICs), EEG=pop_subcomp(EEG,removeICs,0); end
            row.removed_ics=char(strjoin(string(removeICs),';'));

            % 后续插值会改变通道结构；完整ICA结果仍保留在Stage05/审核文件中。
            EEG.icaweights=[]; EEG.icasphere=[]; EEG.icawinv=[];
            EEG.icaact=[]; EEG.icachansind=[];
            if isfield(EEG.reject,'SASICA')
                EEG.reject=rmfield(EEG.reject,'SASICA');
            end
            if isfield(EEG.etc,'ic_classification')
                EEG.etc=rmfield(EEG.etc,'ic_classification');
            end

            %% 用Stage03保存的Stage01完整坐标插值已确认坏导
            m3=EEG.etc.preprocessing.stage03;
            assert(isfield(m3,'full_chanlocs_before_removal') && ...
                isfield(m3,'all_bad_channels'), ...
                'Stage03 interpolation metadata is missing.');
            [EEG,badLabels]=Stage06Utils.interpolateScalp(EEG,cfg);
            row.interpolated_channels=char(strjoin(string(badLabels),';'));

            %% 插值后以完整头皮集合重新平均参考；A1/A2和双极辅助通道不参与
            excludeIdx=EEGPipelineUtils.presentIndices(EEG, ...
                [cfg.channels.mastoids,cfg.channels.aux]);
            EEG=pop_reref(EEG,[],'exclude',excludeIdx);

            % 最终重参考后统一执行-200..0 ms基线；不依赖Stage04是否做过基线。
            m4=EEG.etc.preprocessing.stage04;
            baselineMs=[-200 0];
            assert(EEG.times(1)<=baselineMs(1)+1000/EEG.srate && EEG.times(end)>=baselineMs(2), ...
                'Epoch does not cover the requested -200..0 ms baseline.');
            actualBaseline=[max(baselineMs(1),EEG.times(1)) baselineMs(2)];
            EEG=pop_rmbase(EEG,actualBaseline);

            %% 仅头皮通道做试次QC；默认绝对幅值±100 uV，峰峰值可选（默认关闭）
            [~,scalpIdx]=EEGPipelineUtils.scalpChannels(EEG,cfg);
            lockEvents=m4.lock_events;
            locks=EEGPipelineUtils.epochLocks(EEG,lockEvents);
            [reject,trialQC]=Stage06Utils.trialQC(EEG,scalpIdx,s.trialQC);
            epoch=(1:EEG.trials)';
            trialLog=table(repmat(string(id),EEG.trials,1),epoch,locks, ...
                'VariableNames',{'subject_id','epoch','lock_event'});
            % Keep original lock identities through rejection for Stage04 traceability.
            if isfield(m4,'epoch_manifest')
                M=struct2table(m4.epoch_manifest,'AsArray',true);
                assert(height(M)==EEG.trials,'Stage04 trial manifest count mismatch.');
                trialLog.event_uid=string(M.event_uid);
                trialLog.trial_uid=string(M.trial_uid);
            end
            trialLog=[trialLog trialQC]; writetable(trialLog,trialFile);

            codes=string(lockEvents)'; n=numel(codes);
            before=zeros(n,1); rejected=zeros(n,1);
            for j=1:n
                hit=locks==codes(j); before(j)=nnz(hit);
                rejected(j)=nnz(reject & hit);
            end
            retained=before-rejected; retainedFractionByCode=retained./before;
            writetable(table(repmat(string(id),n,1),codes,before,rejected, ...
                retained,retainedFractionByCode,'VariableNames', ...
                {'subject_id','event_code','epochs_before_rejection', ...
                'rejected','retained','retained_fraction'}),eventFile);
            assert(all(retained(before>0)>0),'至少一个原本存在的事件码没有保留试次。');

            originalEpochs=EEG.trials; rejectedEpochs=find(reject)';
            retainedFraction=1-mean(reject);
            EEG=pop_rejepoch(EEG,reject',0);
            % Branch only after the same epoch rejection; keep surviving mastoids.
            EEGwithMastoids=pop_select(EEG,'nochannel', ...
                EEGPipelineUtils.presentIndices(EEG,cfg.channels.aux));
            EEGwithMastoids=eeg_checkset(EEGwithMastoids,'eventconsistency');
            presentLabels=string({EEGwithMastoids.chanlocs.labels});
            keptMastoids=cellstr(presentLabels(ismember(lower(presentLabels), ...
                lower(string(cfg.channels.mastoids)))));
            keptMastoids=keptMastoids(:)';
            row.with_mastoids_channels=EEGwithMastoids.nbchan;
            row.retained_mastoids=strjoin(keptMastoids,';');
            % Original output: scalp EEG only.

            EEG=pop_select(EEG,'nochannel', ...
                EEGPipelineUtils.presentIndices(EEG,[cfg.channels.aux,cfg.channels.mastoids]));
            EEG=eeg_checkset(EEG,'eventconsistency');
            [finalLabels,~]=EEGPipelineUtils.scalpChannels(EEG,cfg);
            row.final_channels=numel(finalLabels);

            meta=struct('iclabel_classes',{info.classes}, ...
                'iclabel_probabilities',info.classifications, ...
                'removed_ics',removeICs,'interpolated_channels',{badLabels}, ...
                'final_reference','average of complete scalp EEG', ...
                'baseline_applied_ms',actualBaseline, ...
                'protocol',s.protocol,'artifact_method','configured absolute and optional peak-to-peak OR rejection', ...
                'threshold_uv',[-s.trialQC.absoluteThresholdUv s.trialQC.absoluteThresholdUv], ...
                'trial_qc_settings',s.trialQC,'threshold_channels','scalp EEG including interpolated scalp channels', ...
                'rejected_epochs',rejectedEpochs, ...
                'retained_fraction',retainedFraction,'retained_epoch_indices',find(~reject)', ...
                'trial_qc_log',trialFile, ...
                'deleted_non_scalp_channels', ...
                    {[cfg.channels.aux,cfg.channels.mastoids]}, ...
                'sasica',sasicaMeta,'sasica_metrics_file',sasicaFile, ...
                'manual_review_file',reviewFile,'trial_log',trialFile, ...
                'event_log',eventFile,'completed_at',datestr(now,31));
            meta.manual_review=table2struct(review.table);
            meta.output_variant='scalp_only';
            EEG.etc.preprocessing.stage06=meta;
            mastoidMeta=meta;
            mastoidMeta.output_variant='scalp_with_surviving_mastoids';
            mastoidMeta.deleted_non_scalp_channels=cfg.channels.aux;
            mastoidMeta.retained_mastoids=keptMastoids;
            mastoidMeta.mastoid_note=['Excluded from scalp reference, ICA and scalp amplitude ' ...
                'rejection; retained with previous processing, not restored if removed.'];
            EEGwithMastoids.etc.preprocessing.stage06=mastoidMeta;
            [~,sharedIdx]=EEGPipelineUtils.scalpChannels(EEGwithMastoids,cfg);
            assert(isequaln(EEG.data,EEGwithMastoids.data(sharedIdx,:,:)) && ...
                isequaln(EEG.event,EEGwithMastoids.event), ...
                'Final variants must have identical scalp data and events.');
            % Reruns may fill in a missing variant, but never silently replace a
            % pre-existing output from different decisions/processing.
            pairs={outStem,EEG; mastoidStem,EEGwithMastoids};
            for variant=1:2
                if ~cfg.overwrite && EEGPipelineUtils.completeSet(s.outputDir,pairs{variant,1})
                    previous=pop_loadset('filename',[pairs{variant,1} '.set'], ...
                        'filepath',s.outputDir,'loadmode','all');
                    candidate=pairs{variant,2};
                    assert(previous.srate==candidate.srate && ...
                        isequal(string({previous.chanlocs.labels}),string({candidate.chanlocs.labels})) && ...
                        isequaln(previous.data,candidate.data) && ...
                        isequaln(previous.event,candidate.event), ...
                        'Existing %s differs; archive old Stage06 outputs before rerunning.',pairs{variant,1});
                    clear previous candidate
                end
            end
            for variant=1:2
                if cfg.overwrite || ~EEGPipelineUtils.completeSet(s.outputDir,pairs{variant,1})
                    EEGPipelineUtils.saveSet(pairs{variant,2},s.outputDir,pairs{variant,1},cfg.overwrite);
                end
            end
            EEGPipelineUtils.log(logFile,'OUTPUTS | scalp=%s | with_mastoids=%s | kept=%s', ...
                outStem,mastoidStem,row.retained_mastoids);
            clear pairs EEGwithMastoids

            row.original_epochs=originalEpochs;
            row.rejected_epochs=nnz(reject); row.retained_epochs=EEG.trials;
            row.retained_fraction=retainedFraction; row.status='success';
            EEGPipelineUtils.log(logFile, ...
                'SUCCESS | ICs=%s | interpolated=%s | trials=%d/%d (%.1f%%)', ...
                row.removed_ics,row.interpolated_channels,EEG.trials, ...
                originalEpochs,100*retainedFraction);
        end
    catch ME
        row.status='failed'; row.error=ME.message;
        EEGPipelineUtils.log(logFile,'FAILED | %s',ME.message);
        if cfg.stopOnError
            row.finished_at=datestr(now,31);
            records=EEGPipelineUtils.addRecord(records,row);
            EEGPipelineUtils.writeSummary(records,summaryFile); rethrow(ME)
        end
    end
    row.finished_at=datestr(now,31);
    records=EEGPipelineUtils.addRecord(records,row);
    EEGPipelineUtils.writeSummary(records,summaryFile); clear EEG EEGwithMastoids pairs
end

fprintf('Stage06 complete: %s\n',summaryFile);
