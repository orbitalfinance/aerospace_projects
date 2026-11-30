function [nf] = figure_position(TailleH,TailleV,CentrageH,CentrageV)

% [nf] = figure_position(TailleH,TailleV,CentrageH,CentrageV);
%==========================================================================
% Open a figure with a given size and position on the screen
%==========================================================================
% TailleH : horizontal size relative to the screen (0 = small, 1 = large)
% TailleV : vertical size relative to the screen (0 = small, 1 = large)
% CentrageH : horizontal position (0 = left, 1 = right)
% CentrageV : vertical position (0 = bottom, 1 = top)
%==========================================================================

if nargin==0
    help figure_position;
    return;
end;

% Check of the input arguments
TailleMin = 0.1; % minimum size = 10% of the screen
TailleH = min(1,max(TailleMin,TailleH)); 
TailleV = min(1,max(TailleMin,TailleV));
CentrageH = min(1,max(0,CentrageH));
CentrageV = min(1,max(0,CentrageV));

% Screen size
scrsz = get(0,'ScreenSize');

%--------------------------------------------------------------------------
% Extreme points
%--------------------------------------------------------------------------
rogne	= 10;
Bas     = rogne;            % bottom
Haut	= scrsz(4) - rogne;	% top
Gauche	= rogne;            % left
Droite	= scrsz(3) - rogne;	% right

%--------------------------------------------------------------------------
% Horizontal position
%--------------------------------------------------------------------------

% Figure size
largeurmin	= (Droite-Gauche) * TailleMin;
largeur     = (Droite-Gauche) * TailleH - rogne * (1/TailleH-1);
largeur     = max(largeurmin,largeur);

% Range of the horizontal position
PH_gauche = Gauche;
PH_droite = Droite-largeur;

% Horizontal position
PositionH = (1-CentrageH) * PH_gauche + CentrageH * PH_droite;

%--------------------------------------------------------------------------
% Vertical position
%--------------------------------------------------------------------------

% Height of the figure title bar
bandeau	= 0.08*scrsz(4);
rogne	= 12;

% Figure size
hauteur = (Haut-Bas) * TailleV - (1 -TailleV) * rogne - bandeau;

% Range of the vertical position
PV_basse = Bas;
PV_haute = Haut-hauteur-bandeau;

% Vertical position
PositionV = (1-CentrageV) * PV_basse + CentrageV * PV_haute;

%--------------------------------------------------------------------------
% Open the figure
%--------------------------------------------------------------------------
if nargout==0
    figure('Position',[PositionH PositionV largeur hauteur]);        
else
    nf = figure('Position',[PositionH PositionV largeur hauteur]);
end;