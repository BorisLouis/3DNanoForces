function sets = findDatasets(folder)
%FINDDATASETS lists all tracking results in the subfolders of a folder, with
%the conditions that are given in their names
%   The first number in the name of the subfolder is the particle diameter in
%   nm. The file name holds the frequency and the voltage, such as
%   trackResults3_5MHz3V.mat (3.5 MHz, 3 V) or trackResults_100kHz_2v.mat.
%   sets : table with file, session (name of the subfolder), diameter (nm),
%          frequency (Hz) and voltage (V)
    found = dir(fullfile(folder,'*','*.mat'));
    sets  = table('Size',[0 5],'VariableTypes',{'string','string','double','double','double'},...
        'VariableNames',{'file','session','diameter','frequency','voltage'});
    for f = found'
        part = regexp(f.name,'(?<f>\d+([_.]\d+)?)(?<unit>[kM])Hz_?(?<v>\d+(\.\d+)?)V','names','once','ignorecase');
        [~,session] = fileparts(f.folder);
        if isempty(part)
            warning('%s is skipped: no frequency and voltage in its name',f.name); continue
        end
        factor = 1e6; if strcmpi(part.unit,'k'), factor = 1e3; end
        sets(end+1,:) = {string(fullfile(f.folder,f.name)),string(session),str2double(regexp(session,'\d+','match','once')),...
            str2double(strrep(part.f,'_','.'))*factor,str2double(part.v)}; %#ok<AGROW>
    end
    sets = sortrows(sets,{'diameter','session','frequency','voltage'});
end
