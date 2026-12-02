%% Stage01_import_channels
% 导入CURRY，将EEG事件与PsychoPy逐项核对，再定位并删除固定空通道。

clearvars; clc;
addpath(fileparts(mfilename('fullpath')));
cfg=eeg_pipeline_config(); s=cfg.s01;
EEGPipelineUtils.init(cfg,s.inputDir,{s.outputDir,s.logDir}, ...
    {'loadcurry','pop_chanedit','pop_select','pop_saveset'});
files=EEGPipelineUtils.inputFiles(s.inputDir,s.pattern,cfg.maxFiles);
records=struct([]);
summaryFile=fullfile(s.logDir, ...
    ['stage01_summary_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);

for k=1:numel(files)
    source=fullfile(files(k).folder,files(k).name);
    [~,stem]=fileparts(files(k).name); id=EEGPipelineUtils.rawSubjectId(stem);
    task=EEGPipelineUtils.taskInfo(id,cfg); outStem=[id s.outputSuffix];
    logFile=fullfile(s.logDir,[outStem '.txt']);
    row=struct('subject_id',id,'task',task.name,'source_file',source, ...
        'psychopy_file','','events_before',NaN,'events_after',NaN, ...
        'removed_extra_events',NaN,'missing_events',NaN, ...
        'timing_warning_events',NaN,'timing_warning_fraction',NaN, ...
        'timing_qc_fail_events',NaN, ...
        'max_abs_residual_ms',NaN, ...
        'raw_channels',NaN,'final_channels',NaN,'status','running', ...
        'error','','finished_at','');
    EEGPipelineUtils.log(logFile,'START | source=%s',source);

    if cfg.skipCompleted && EEGPipelineUtils.completeSet(s.outputDir,outStem)
        row.status='skipped_existing'; row.finished_at=datestr(now,31);
        records=EEGPipelineUtils.addRecord(records,row);
        EEGPipelineUtils.writeSummary(records,summaryFile); continue
    end

    try
        assert(isfile([source '.dpo']) && isfile([source '.ceo']), ...
            'CURRY .dpo or .ceo sidecar is missing.');
        
        %% 1. 导入CDT并检查采样率、通道数和EEG.event
        EEG=loadcurry(source,'KeepTriggerChannel','True','CurryLocations','False');
        EEG=eeg_checkset(EEG);
        assert(EEG.srate==s.expectedSrate,'Expected %g Hz; found %g Hz.', ...
            s.expectedSrate,EEG.srate);
        assert(EEG.nbchan==s.expectedChannels && EEG.trials==1, ...
            'Expected continuous %d-channel data.',s.expectedChannels);
        EEGPipelineUtils.assertPresent(EEG,[cfg.channels.fixedEmpty, ...
            {cfg.channels.trigger},cfg.channels.aux,cfg.channels.mastoids]);
        [typesBefore,~]=EEGPipelineUtils.validateEvents(EEG,{});
        row.events_before=numel(EEG.event); row.raw_channels=EEG.nbchan;

        %% 2. 根据任务定位PsychoPy文件，核对mark的数量/顺序/时间并删除额外mark
        [expected,behaviorFile]=EEGPipelineUtils.psychopyEvents(id,cfg);
        row.psychopy_file=behaviorFile;
        [expected,trialIdentity]=stage01PrepareTrialIds( ...
            expected,behaviorFile,id,task.number);
        writetable(expected,fullfile(s.logDir,[outStem '_psychopy_expected.csv']));
        [EEG,eventQc]=EEGPipelineUtils.reconcileEvents( ...
            EEG,expected,cfg,s.logDir,outStem);
        [EEG,trialIdentity]=stage01InstallTrialIds( ...
            EEG,expected,trialIdentity,s.logDir,outStem);
        row.events_after=numel(EEG.event);
        row.removed_extra_events=eventQc.removed_extra_events;
        row.missing_events=eventQc.missing_eeg_events;
        row.timing_warning_events=eventQc.timing_warning_events;
        row.timing_warning_fraction=eventQc.timing_warning_fraction;
        row.timing_qc_fail_events=eventQc.timing_qc_fail_events;
        row.max_abs_residual_ms=eventQc.max_abs_residual_ms;
        [typesAfter,~]=EEGPipelineUtils.validateEvents(EEG,{});
        before=EEGPipelineUtils.eventCounts(typesBefore);
        before.source=repmat("EEG_before",height(before),1);
        after=EEGPipelineUtils.eventCounts(typesAfter);
        after.source=repmat("EEG_after",height(after),1);
        behavior=EEGPipelineUtils.eventCounts(expected.event_code);
        behavior.source=repmat("PsychoPy_expected",height(behavior),1);
        writetable([before;behavior;after], ...
            fullfile(s.logDir,[outStem '_event_counts.csv']));

        %% 3. 按通道名匹配EEGLAB standard_1005标准坐标
        EEG=pop_chanedit(EEG,'lookup',s.locationFile);
        labels={EEG.chanlocs.labels};
        noLocation=[cfg.channels.fixedEmpty,{cfg.channels.trigger},cfg.channels.aux];
        locationIdx=find(~cellfun(@(x) any(strcmpi(x,noLocation)),labels));
        EEGPipelineUtils.requireCoordinates(EEG,locationIdx);

        %% 4. 事件核对成功后删除固定空通道和Trigger数据通道
        eventCount=numel(EEG.event);
        remove=[cfg.channels.fixedEmpty,{cfg.channels.trigger}];
        EEG=pop_select(EEG,'nochannel',remove);
        EEG=eeg_checkset(EEG,'eventconsistency');
        assert(EEG.nbchan==s.expectedChannels-numel(remove), ...
            'Unexpected channel count after fixed removal.');
        assert(numel(EEG.event)==eventCount, ...
            'Deleting Trigger channel changed EEG.event.');
        EEGPipelineUtils.assertPresent(EEG, ...
            [cfg.channels.aux,cfg.channels.mastoids]);

        %% 5. 记录在线REF信息
        EEG.etc.preprocessing.stage01=struct( ...
            'online_reference','REF between Cz and CPz', ...
            'online_reference_saved_as_channel',false, ...
            'planned_offline_reference','average of valid scalp EEG', ...
            'task_number',task.number,'task_name',task.name, ...
            'psychopy_file',behaviorFile,'event_reconciliation',eventQc, ...
            'trial_identity',trialIdentity, ...
            'location_file',s.locationFile,'removed_channels',{remove}, ...
            'source_file',source,'completed_at',datestr(now,31));
        EEG=EEGPipelineUtils.saveSet(EEG,s.outputDir,outStem,cfg.overwrite);

        row.final_channels=EEG.nbchan; row.status='success';
        EEGPipelineUtils.log(logFile, ...
            ['SUCCESS | expected=%d | removed=%d | missing=%d | ' ...
             'timing_warning=%d (%.3f%%) | timing_fail=%d | ' ...
             'max_residual=%.1f ms | channels=%d'], ...
            eventQc.expected_events,eventQc.removed_extra_events, ...
            eventQc.missing_eeg_events,eventQc.timing_warning_events, ...
            100*eventQc.timing_warning_fraction,eventQc.timing_qc_fail_events, ...
            eventQc.max_abs_residual_ms, ...
            EEG.nbchan);
    catch ME
        row.status='failed'; row.error=ME.message;
        EEGPipelineUtils.log(logFile,'FAILED | %s',ME.message);
        row.finished_at=datestr(now,31);
        records=EEGPipelineUtils.addRecord(records,row);
        EEGPipelineUtils.writeSummary(records,summaryFile);
        if cfg.stopOnError, rethrow(ME); end
        continue
    end
    row.finished_at=datestr(now,31);
    records=EEGPipelineUtils.addRecord(records,row);
    EEGPipelineUtils.writeSummary(records,summaryFile); clear EEG
end

fprintf('Stage01 complete: %s\n',summaryFile);


function [expected,identity]=stage01PrepareTrialIds(expected,behaviorFile,id,taskNumber)
% Build identities from the SAME source table used for event reconstruction.
% This version deliberately supports task 1-3; task 4 has no original trialID.
assert(ismember(taskNumber,1:3), ...
    'This trial-ID update supports tasks 1-3; task 4 needs its own trial definition.');
raw=readtable(behaviorFile,'VariableNamingRule','preserve','TextType','string');
assert(all(ismember({'blockID','trialID'},raw.Properties.VariableNames)), ...
    'Original blockID/trialID columns are required; IDs will not be guessed.');
b=stage01IdText(raw,'blockID'); t=stage01IdText(raw,'trialID');
c=stage01IdText(raw,'conditionFile'); d=stage01IdText(raw,'date');
s=stage01IdText(raw,'session');
valid=b~="" & t~=""; groupStart=nan(height(raw),1); run=ones(height(raw),1);
imageTime=nan(height(raw),1);
if ismember('image.started',raw.Properties.VariableNames)
    imageTime=stage01IdNumber(raw.('image.started'));
end
lastImage=NaN; runNo=1;
for r=1:height(raw)
    newRun=r>1 && (d(r)~=d(r-1) || s(r)~=s(r-1));
    if isfinite(imageTime(r))
        newRun=newRun || (isfinite(lastImage) && imageTime(r)<lastImage-1);
        lastImage=imageTime(r);
    end
    if newRun, runNo=runNo+1; end
    run(r)=runNo;
    if ~valid(r), continue; end
    same=r>1 && valid(r-1) && run(r)==run(r-1) && b(r)==b(r-1) && ...
        t(r)==t(r-1) && c(r)==c(r-1);
    if same
        groupStart(r)=groupStart(r-1);
    else
        groupStart(r)=r;
    end
end
rows=double(expected.psychopy_row);
assert(all(isfinite(rows) & rows==fix(rows) & rows>=1 & rows<=height(raw)), ...
    'Expected event has an invalid original behavior row.');
assert(all(valid(rows)),'An experimental event lacks original blockID/trialID.');
% Adjacent redo records with no explicit boundary must not be combined.
for first=unique(groupStart(rows))'
    rr=find(groupStart==first); values=imageTime(rr); values=values(isfinite(values));
    assert(numel(unique(values))<=1, ...
        'Ambiguous repeated trial near behavior row %d; review run boundaries.',first);
end
expected.dataset_id=repmat(string(id),height(expected),1);
expected.task_number=repmat(taskNumber,height(expected),1);
expected.blockID=b(rows); expected.trialID=t(rows);
expected.behavior_run=run(rows);
expected.behavior_group_start_row=groupStart(rows);
expected.trial_uid=string(id)+"|run"+string(run(rows))+"|row"+ ...
    string(groupStart(rows))+"|block"+b(rows)+"|trial"+t(rows);
% Distinct stimulus scenes of a trial share one UID; the same scene cannot repeat.
key=expected.trial_uid+"|scene"+string(expected.scene_number);
assert(numel(unique(key))==height(expected), ...
    'Repeated same-scene identity; review behavior duplicates before processing.');
fid=fopen(behaviorFile,'rb'); assert(fid>=0,'Cannot read behavior source.');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes=fread(fid,Inf,'*uint8');
md=java.security.MessageDigest.getInstance('SHA-256'); md.update(bytes);
hash=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
identity=struct('version','20261111_ids_only','behavior_file',behaviorFile, ...
    'behavior_sha256',hash,'task_number',taskNumber, ...
    'row_convention','1-based readtable row excluding header', ...
    'behavior_results_join','deferred to analysis using trial_uid/source rows');
end

function [EEG,identity]=stage01InstallTrialIds(EEG,expected,identity,logDir,stem)
% Use the already accepted expected_index correspondence; never rematch by RT/time.
textNames={'dataset_id','blockID','trialID','trial_uid'};
numberNames={'task_number','behavior_run','behavior_group_start_row'};
for j=1:numel(textNames), [EEG.event.(textNames{j})]=deal(''); end
for j=1:numel(numberNames), [EEG.event.(numberNames{j})]=deal(NaN); end
indices=zeros(0,1); erows=zeros(0,1);
for k=1:numel(EEG.event)
    if ~isfield(EEG.event,'psychopy_expected_index'), error('Missing accepted correspondence.'); end
    q=EEG.event(k).psychopy_expected_index;
    if isempty(q) || ~isscalar(q) || ~isfinite(q), continue; end
    hit=find(expected.expected_index==q);
    assert(numel(hit)==1,'Expected event identity is not unique.');
    assert(string(EEG.event(k).type)==string(expected.event_code(hit)), ...
        'Event code differs from accepted expected event %d.',q);
    assert(EEG.event(k).psychopy_row==expected.psychopy_row(hit), ...
        'Behavior row differs from accepted expected event %d.',q);
    for j=1:numel(textNames)
        name=textNames{j}; EEG.event(k).(name)=char(expected.(name)(hit));
    end
    for j=1:numel(numberNames)
        name=numberNames{j}; EEG.event(k).(name)=expected.(name)(hit);
    end
    indices(end+1,1)=k; erows(end+1,1)=hit; %#ok<AGROW>
end
assert(numel(unique(erows))==numel(erows),'Duplicate accepted event correspondence.');
assert(numel(erows)==height(expected), ...
    'Standard Stage01 requires every expected event to have one accepted EEG event.');
map=expected(erows,:);
map.eeg_event_index_after_cleanup=indices;
map.eeg_sample_one_based=reshape([EEG.event(indices).latency],[],1);
map.eeg_time_sec=(map.eeg_sample_one_based-1)/EEG.srate;
map.timing_residual_ms=reshape([EEG.event(indices).timing_residual_ms],[],1);
map.timing_qc_fail=reshape([EEG.event(indices).timing_qc_fail],[],1);
path=fullfile(logDir,[stem '_event_trial_map.csv']); writetable(map,path);
% Enrich the existing reconciliation CSV as well, retaining its import indices.
pathRecon=fullfile(logDir,[stem '_event_reconciliation.csv']);
recon=readtable(pathRecon,'VariableNamingRule','preserve','TextType','string');
[found,loc]=ismember(recon.expected_index,expected.expected_index);
assert(all(found),'Reconciliation CSV has an unknown expected index.');
allNames=[textNames,numberNames];
for j=1:numel(allNames)
    name=allNames{j}; recon.(name)=expected.(name)(loc);
end
writetable(recon,pathRecon);
identity.event_trial_map=path; identity.matched_events=height(map);
identity.represented_trials=numel(unique(map.trial_uid));
end

function value=stage01IdText(T,name)
value=repmat("",height(T),1);
if ~ismember(name,T.Properties.VariableNames), return; end
x=T.(name);
if isnumeric(x)
    value=compose("%.17g",double(x)); 
    value(~isfinite(x))="";
else
    value=strtrim(string(x)); value(ismissing(value) | lower(value)=="nan")="";
end
value=value(:);
end

function value=stage01IdNumber(x)
% Keep numeric timing data numeric. Default numeric-to-string formatting loses precision.
if isnumeric(x), value=double(x); else, value=str2double(strtrim(string(x))); end
value=value(:);
end
