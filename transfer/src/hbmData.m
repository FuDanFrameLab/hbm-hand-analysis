function f = hbmData(varargin)
% Jobs run in results/<job>. Direct calls from the code folder are also supported.
if isfolder('src') && isfolder('data')
    base='data';
else
    base=fullfile('..','..','data');
end
f=fullfile(base,varargin{:});
assert(isfile(f),'Missing input: %s',f);
end