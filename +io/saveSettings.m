function saveSettings(data,p)
%SAVESETTINGS writes the settings of an analysis next to its figures
    fid = fopen([io.outputName(data,'settings',p) '.json'],'w');
    fwrite(fid,jsonencode(p,'PrettyPrint',true));
    fclose(fid);
end
