function name = frequencyLabel(f)
%FREQUENCYLABEL frequency (Hz) as text in kHz or MHz
    if f < 1e6, name = sprintf('%g kHz',f/1e3); else, name = sprintf('%g MHz',f/1e6); end
end
