function titre=mktit(titre,titp)

% titre=mktit(titre,titp);
%--------------------------------------------------------------------------
% Append one line to a (multi-line) text, padding with blanks
%--------------------------------------------------------------------------
% titre = header text, possibly with several lines
% titp  = line to append below the header
%--------------------------------------------------------------------------

% Author:   Philippe Mouyon, ONERA


deblank(titp);

siztit=size(titre,2);
siztitp=size(titp,2);
plus=siztitp-siztit;

if plus<0
  fin=blanks(-plus);
  titp=[titp,fin];
elseif plus>0
  fin=blanks(plus);
  nlig=size(titre,1);
  tit=[];
  for k=1:nlig
    tampon=titre(k,:);
    tampon=[tampon,fin];
    tit=[tit;tampon];
  end;
  titre=tit;
end;

titre=[titre;titp];
