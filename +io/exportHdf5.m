function exportHdf5(data,p)
%EXPORTHDF5 writes the prepared tracks to /tracks with columns id,t,x,y,z,movie
    file = [io.outputName(data,'tracks',p) '.h5'];
    if isfile(file), delete(file); end
    T     = data.tracks;
    block = [T.trace T.time T.x T.y T.z T.movie];
    h5create(file,'/tracks',size(block),'ChunkSize',[min(size(block,1),1e5) 6]);
    h5write(file,'/tracks',block);
    h5writeatt(file,'/tracks','columns','id,t,x,y,z,movie');
    h5writeatt(file,'/tracks','units','t:s; x,y,z:nm; z=0 at the interface if aligned in z');
end
