function s=xmlEscape(s)
s=strrep(s,'&','&amp;');
s=strrep(s,'<','&lt;');
s=strrep(s,'>','&gt;');
s=strrep(s,'"','&quot;');
s=strrep(s,'''','&apos;');
end
