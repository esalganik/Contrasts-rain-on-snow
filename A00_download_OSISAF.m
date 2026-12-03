%% A00_download_OSISAF - Download missing OSI SAF drift fields for A01
% The validated A01 M3 backtracker needs overlapping 48 h drift fields
% from 1 April 2025 until its first GPS fixes in July 2025.
% The extra boundary days support A01's one-day gap interpolation.
% Existing valid NetCDF files are not downloaded again.
clear; clc
root = fileparts(mfilename('fullpath'));
outDir = fullfile(root,'data','ice_drift_osisaf');
if ~isfolder(outDir), mkdir(outDir); end

% The source URL pattern is preserved from the supplied A00 script.
% If the server relocates data, update only this setting.
baseURL = ['https://thredds.met.no/thredds/fileServer/' ...
    'osisaf/met.no/ice/drift_lr/merged/'];

% 48 h fields are indexed by their END date at 12:00 UTC.
firstEnd = datetime(2025,3,31);
lastEnd  = datetime(2025,8,1);
endDays = (firstEnd:days(1):lastEnd)';
opts = weboptions('Timeout',180);

nExisting=0; nDownloaded=0; failures=strings(0,1);
for k=1:numel(endDays)
    tEnd = endDays(k)+hours(12);
    tStart = tEnd-days(2);
    filename = sprintf('ice_drift_nh_polstere-625_multi-oi_%s-%s.nc', ...
        datestr(tStart,'yyyymmddHHMM'), datestr(tEnd,'yyyymmddHHMM'));
    outFile = fullfile(outDir,filename);

    if isfile(outFile) && isValidDriftFile(outFile)
        nExisting=nExisting+1;
        continue
    end

    url = [baseURL datestr(tEnd,'yyyy/mm') '/' filename];
    tempFile = [outFile '.part'];
    if isfile(tempFile), delete(tempFile); end
    try
        websave(tempFile,url,opts);
        assert(isValidDriftFile(tempFile), ...
            'Downloaded file is not a valid OSI SAF NetCDF drift field.');
        % A previously corrupt file is replaced only after validation.
        [ok,msg] = movefile(tempFile,outFile,'f');
        assert(ok,'%s',msg);
        nDownloaded=nDownloaded+1;
        fprintf('Downloaded: %s\n',filename);
    catch ME
        if isfile(tempFile), delete(tempFile); end
        warning('A00:DownloadFailed','%s: %s',filename,ME.message);
        failures(end+1,1)=string(filename); %#ok<SAGROW>
    end
end
fprintf('\nOSI SAF files: %d already present, %d downloaded, %d failed.\n', ...
    nExisting,nDownloaded,numel(failures));
if ~isempty(failures)
    error('A00:Incomplete','%d OSI SAF files could not be retrieved. Retry A00; valid existing files will be skipped. First failure: %s', ...
        numel(failures),failures(1));
end
fprintf('OSI SAF download set complete: %s\n',outDir);

%% Local helper (checks metadata, not just file existence)
function tf=isValidDriftFile(path)
tf=false;
if ~isfile(path), return; end
try
    f=dir(path);
    if f.bytes<1024, return; end
    info=ncinfo(path);
    vars=string({info.Variables.Name});
    tf=all(ismember(["lat","lon","lat1","lon1","status_flag"],vars));
catch
    tf=false;
end
end
