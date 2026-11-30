function []=subplot_text(varargin);

% subplot_text(nl,nc,n,titre,FontWeight,FontSize);
%--------------------------------------------------------------------------
%  Opens a subplot, writes a text in it and hides the axes.
%--------------------------------------------------------------------------
%  nl,nc,n or N : same syntax as subplot
%  titre        : (multi-line) text written in place of the subplot
%  FontWeight, FontSize : text font weight and size
%--------------------------------------------------------------------------

% Author:   Philippe Mouyon, ONERA


nl = varargin{1};
if ischar(nl)
    
    %------------------------------------
    % SYNTAX : subplot_text(titre,[]);
    %------------------------------------
    titre = nl;
    varother = {varargin{2:end}};
    
elseif isnumeric(nl)
    
    nc = varargin{2};
    if ischar(nc)
        
        %------------------------------------
        % SYNTAX :  subplot(N,titre,[]);
        %------------------------------------
        titre = nc;
        subplot(nl);
        varother = {varargin{3:end}};
        
    elseif isnumeric(nc)
        
        n     = varargin{3};
        titre = varargin{4};
        
        %----------------------------------------
        % SYNTAX :  subplot(nl,nc,n,titre,[]);
        %----------------------------------------
        subplot(nl,nc,n);
        varother = {varargin{5:end}};

    end;
end;

%----------------------------------------
% Font weight and size arguments
%----------------------------------------
FontSize   = 10;
FontWeight = 'normal';

narg = length(varother);
for k = 1:narg
    qwe = varother{k};
    if ischar(qwe) FontWeight = qwe; end;
    if isnumeric(qwe) FontSize = qwe; end;
end;


%----------------------------------------
% Write the text
%----------------------------------------
if size(titre,1)==1
    ypos = 0;
else
    ypos = 0.5;
end;
h=text(0,ypos,titre,'FontWeight',FontWeight,'FontSize',FontSize);
set(gca,'Visible','off');



