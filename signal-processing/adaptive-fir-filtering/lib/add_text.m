function titre=add_text(titre,textp)

% titre = add_text(titre,textp);
%--------------------------------------------------------------------------
% Vertical concatenation of (multi-line) texts
%--------------------------------------------------------------------------
% titre = header text, possibly with several lines
% textp = other text to append below the header
%--------------------------------------------------------------------------

% Author:   Philippe Mouyon, ONERA


nligtxt=size(textp,1);

for k=1:nligtxt
  titre=mktit(titre,textp(k,:));
end;
