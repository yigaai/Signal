%% Stage05_run_ica
% Continuous Stage03 -> 256 Hz / 1-Hz HP -> EXACT Stage04 event manifest -> ICA.
% NO ASR, NO bad-time detection/reconstruction/deletion, NO baseline correction.
clearvars; clc;
addpath(fileparts(mfilename('fullpath')));
cfg=Stage045Utils.settings(eeg_pipeline_config()); s=cfg.s05;
EEGPipelineUtils.init(cfg,s.mainInputDir,{s.outputDir,s.trainingDir,s.logDir}, ...
    {'pop_loadset','pop_select','pop_resample','pop_eegfiltnew','pop_epoch','pop_runica','pop_saveset'});
assert(s.trainingSrate==256 && s.trainingHighpass==1,'Expected 256-Hz / 1-Hz training settings.');
files=EEGPipelineUtils.inputFiles(s.mainInputDir,s.pattern,cfg.maxFiles);
records=struct([]); summaryFile=fullfile(s.logDir, ...
    ['stage05_summary_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
for k=1:numel(files)
    mainSource=fullfile(files(k).folder,files(k).name);
    [~,stem]=fileparts(files(k).name); id=EEGPipelineUtils.subjectId(stem,s.inputSuffix);
    continuousName=[id s.trainingSourceSuffix '.set'];
    continuousSource=fullfile(s.trainingInputDir,continuousName);
    mainStem=[id s.outputSuffix]; trainStem=[id s.trainingSuffix];
    weightsFile=fullfile(s.trainingDir,[id '_s05_ica_weights.mat']);
    qcStem=fullfile(s.logDir,[id '_s05_training_qc']);
    mappingFile=fullfile(s.logDir,[id '_s05_epoch_match.csv']);
    logFile=fullfile(s.logDir,[mainStem '.txt']);
    row=struct('subject_id',id,'scalp_channels',NaN,'data_rank',NaN, ...
        'epoch_count',NaN,'total_samples',NaN,'ica_components',NaN, ...
        'status','running','error','','finished_at','');
    try
        if cfg.skipCompleted && EEGPipelineUtils.completeSet(s.outputDir,mainStem)
            existing=pop_loadset('filename',[mainStem '.set'],'filepath',s.outputDir,'loadmode','info');
            assert(isfield(existing.etc.preprocessing.stage05,'protocol') && ...
                strcmp(existing.etc.preprocessing.stage05.protocol,s.protocol), ...
                'Existing Stage05 uses a different protocol; archive old Stage05 outputs first.');
            assert(EEGPipelineUtils.completeSet(s.trainingDir,trainStem) && ...
                isfile(weightsFile) && isfile([qcStem '.xlsx']) && isfile(mappingFile), ...
                'Stage05 output is incomplete; inspect/archive before rerunning.');
            row.status='skipped_existing';
        else
            if ~cfg.overwrite
                paths={fullfile(s.outputDir,[mainStem '.set']), ...
                    fullfile(s.outputDir,[mainStem '.fdt']), ...
                    fullfile(s.trainingDir,[trainStem '.set']), ...
                    fullfile(s.trainingDir,[trainStem '.fdt']),weightsFile};
                assert(~any(cellfun(@isfile,paths)), ...
                    'Existing/partial Stage05 outputs found; archive them before rerunning.');
            end
            EEGmain=pop_loadset('filename',files(k).name,'filepath',files(k).folder,'loadmode','all');
            EEGmain=eeg_checkset(EEGmain,'eventconsistency');
            assert(EEGmain.srate==512 && ~isempty(EEGmain.epoch), ...
                'Main input must be 512-Hz Stage04 epochs.');
            st=EEGmain.etc.preprocessing.stage04;
            assert(isfield(st,'protocol') && strcmp(st.protocol,s.protocol) && ...
                isfield(st,'baseline_applied') && ~st.baseline_applied, ...
                'Rerun NEW Stage04_epoch first; old baselined Stage04 is incompatible.');
            M=struct2table(st.epoch_manifest,'AsArray',true);
            assert(height(M)==EEGmain.trials && all(M.kept) && ...
                isequal(double(M.epoch_index(:)),(1:EEGmain.trials)'), ...
                'Main epoch manifest/order is inconsistent.');
            M.event_uid=string(M.event_uid); M.event_code=string(M.event_code);
            [mainUID]=Stage045Utils.lockUIDs(EEGmain);
            assert(isequal(mainUID,M.event_uid),'Stage04 waveform epochs do not match saved manifest.');
            [mainScalpLabels,mainScalpIdx]=EEGPipelineUtils.scalpChannels(EEGmain,cfg);
            assert(isfile(continuousSource),'Missing Stage03 source: %s',continuousSource);
            EEGsource=pop_loadset('filename',continuousName,'filepath',s.trainingInputDir,'loadmode','all');
            EEGsource=eeg_checkset(EEGsource,'eventconsistency');
            assert(EEGsource.srate==512 && EEGsource.trials==1,'Stage03 must be continuous 512-Hz data.');
            [EEGsource,~,P]=Stage045Utils.manifest(EEGsource,id,continuousSource);
            original=st.source_identity;
            fields={'source_pnts','source_srate','source_labels','source_event_types', ...
                'source_event_latencies','source_ref','source_sha256'};
            for f=1:numel(fields)
                assert(isequaln(P.(fields{f}),original.(fields{f})), ...
                    'Stage03 differs from the source used by Stage04: %s',fields{f});
            end
            [scalpLabels,~]=EEGPipelineUtils.scalpChannels(EEGsource,cfg);
            EEGPipelineUtils.assertLabelOrder(scalpLabels,mainScalpLabels,'Stage03/04 scalp');
            assert(isequaln(EEGsource.ref,EEGmain.ref),'Stage03/04 reference metadata differs.');
            EEGtrain=pop_select(EEGsource,'channel',scalpLabels); clear EEGsource
            EEGtrain=pop_resample(EEGtrain,s.trainingSrate);
            EEGtrain=pop_eegfiltnew(EEGtrain,'locutoff',s.trainingHighpass,'plotfreqz',0);
            assert(EEGtrain.trials==1 && EEGtrain.srate==256,'Unexpected continuous training format.');
            % Identify the original locking events AFTER resampling by preserved UID.
            allUID=strings(numel(EEGtrain.event),1);
            for e=1:numel(EEGtrain.event)
                if ~isempty(EEGtrain.event(e).s045_uid)
                    allUID(e)=string(EEGtrain.event(e).s045_uid);
                end
            end
            identified=allUID(strlength(allUID)>0);
            assert(numel(unique(identified))==numel(identified),'Event identities lost/duplicated during resampling.');
            [found,idx]=ismember(M.event_uid,allUID);
            assert(all(found),'A Stage04 locking event was lost during resampling.');
            [types,lat]=EEGPipelineUtils.validateEvents(EEGtrain,{});
            assert(isequal(types(idx),M.event_code),'Event codes changed during resampling.');
            newTime=(lat(idx)-1)/EEGtrain.srate;
            errorMs=1000*(newTime(:)-M.original_time_sec);
            assert(all(abs(errorMs)<=1000/EEGtrain.srate+1e-6), ...
                'Resampled locking-event time mismatch exceeds one training sample.');
            targetLatency=lat(idx);
            reasons=Stage045Utils.structuralReasons(EEGtrain,targetLatency,st.epoch_sec);
            assert(all(reasons==""), ...
                'A Stage04 epoch is incomplete at 256 Hz; inspect source boundaries, do not silently drop it.');
            [EEGtrain,trainUID]=Stage045Utils.epoch(EEGtrain,idx,st.epoch_sec);
            assert(isequal(trainUID,M.event_uid),'Training epochs differ from Stage04 identity/order.');
            match=M(:,{'subject_id','event_uid','trial_uid','epoch_index','event_code','original_time_sec'});
            match.training_event_time_sec=newTime(:); match.time_error_ms=errorMs;
            match.training_srate_hz=repmat(256,height(M),1); writetable(match,mappingFile);

            %% Only numerical QC: amount + relative-SVD rank across ALL epochs.
            [dataRank,qc]=Stage045Utils.rankQC(EEGtrain,s);
            qc.subject_id=id; qc.asr_applied=false; qc.baseline_applied=false;
            Q=struct2table(qc,'AsArray',true);
            writetable(Q,[qcStem '.csv']); writetable(Q,[qcStem '.xlsx'],'Sheet','training_QC');
            row.scalp_channels=EEGtrain.nbchan; row.data_rank=dataRank;
            row.epoch_count=EEGtrain.trials; row.total_samples=qc.total_samples;
            assert(qc.gate_pass, ...
                ['ICA QC failed: rank=%d (minimum %d), samples/channels^2=%g (minimum %g). ' ...
                 'See training_qc.xlsx; no ICA was run.'], ...
                dataRank,qc.minimum_expected_rank,qc.samples_per_channel_squared, ...
                qc.minimum_samples_per_channel_squared);
            rng(s.randomSeed,'twister');
            if dataRank<EEGtrain.nbchan
                consoleText=evalc(['EEGtrain=pop_runica(EEGtrain,''icatype'',''runica'',' ...
                    '''extended'',1,''pca'',dataRank,''interrupt'',''on'');']);
            else
                consoleText=evalc(['EEGtrain=pop_runica(EEGtrain,''icatype'',''runica'',' ...
                    '''extended'',1,''interrupt'',''on'');']);
            end
            EEGPipelineUtils.writeText(fullfile(s.logDir,[id '_s05_runica_console.txt']),consoleText,true);
            EEGtrain=eeg_checkset(EEGtrain);
            assert(~isempty(EEGtrain.icaweights) && ...
                all(isfinite(EEGtrain.icaweights(:))) && all(isfinite(EEGtrain.icasphere(:))), ...
                'ICA did not produce finite weights/sphere.');
            row.ica_components=size(EEGtrain.icaweights,1);
            assert(row.ica_components==dataRank,'ICA output dimension differs from requested rank.');
            meta=struct('protocol',s.protocol,'algorithm','Extended Infomax', ...
                'training_source',continuousSource,'main_source',mainSource, ...
                'training_srate_hz',256,'training_highpass_hz',1, ...
                'training_epoched',true,'epoch_sec',st.epoch_sec, ...
                'baseline_applied',false,'main_data_epoched_and_baselined',false, ...
                'asr_training_only',false,'asr_applied',false, ...
                'bad_time_detection_applied',false,'manual_review_required',false, ...
                'training_data_rank',dataRank,'training_qc',qc, ...
                'channel_labels',{scalpLabels},'epoch_event_uids',{cellstr(trainUID)}, ...
                'epoch_match_log',mappingFile,'weights_source',weightsFile, ...
                'random_seed',s.randomSeed,'completed_at',datestr(now,31));
            EEGtrain.etc.preprocessing.stage05=meta;
            EEGtrain=EEGPipelineUtils.saveSet(EEGtrain,s.trainingDir,trainStem,cfg.overwrite);
            ICA=struct('icaweights',EEGtrain.icaweights,'icasphere',EEGtrain.icasphere, ...
                'icawinv',pinv(EEGtrain.icaweights*EEGtrain.icasphere), ...
                'channel_labels',{scalpLabels},'metadata',meta); %#ok<NASGU>
            save(weightsFile,'ICA','-v7.3');

            %% Spatial-weight transfer only; no IC subtraction and no baseline operation.
            originalData=EEGmain.data; originalEvents=EEGmain.event;
            originalTimes=EEGmain.times; originalEpochs=EEGmain.epoch;
            EEGmain.icaweights=EEGtrain.icaweights; EEGmain.icasphere=EEGtrain.icasphere;
            EEGmain.icawinv=pinv(EEGmain.icaweights*EEGmain.icasphere);
            EEGmain.icachansind=mainScalpIdx; EEGmain.icaact=[];
            EEGmain.etc.preprocessing.stage05=meta;
            EEGmain=eeg_checkset(EEGmain);
            assert(isequaln(EEGmain.data,originalData) && isequaln(EEGmain.event,originalEvents) && ...
                isequaln(EEGmain.times,originalTimes) && isequaln(EEGmain.epoch,originalEpochs) && ...
                EEGmain.srate==512,'ICA transfer changed the main data/events/timing.');
            clear originalData originalEvents originalTimes originalEpochs
            EEGmain=EEGPipelineUtils.saveSet(EEGmain,s.outputDir,mainStem,cfg.overwrite);
            row.status='success';
            EEGPipelineUtils.log(logFile,'SUCCESS | epochs=%d | rank=%d | ICs=%d | ASR=false', ...
                row.epoch_count,dataRank,row.ica_components);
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
    EEGPipelineUtils.writeSummary(records,summaryFile);
    clear EEGmain EEGtrain existing originalData originalEvents originalTimes originalEpochs
end
fprintf('Stage05 complete: %s\n',summaryFile);
