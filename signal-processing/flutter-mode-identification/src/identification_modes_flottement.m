%% IDENTIFICATION PARAMÉTRIQUE DES MODES DE FLOTTEMENT PAR UNE MÉTHODE SPECTRALE
%
% BE2 Modélisation - ISAE-SUPAERO (2022)
% Auteurs : Santo Mancuso, Vincenzo Cavalieri
%
% Objet :
%   1) Analyse spectrale par la technique du périodogramme :
%      - autocorrélation d'un bruit pseudo-blanc gaussien de variance 2 ;
%      - périodogramme d'une sinusoïde (2,4 Hz) non bruitée puis bruitée ;
%      - moyenne et écart type du périodogramme sur 500 simulations.
%   2) Identification non paramétrique de la fonction de transfert d'un
%      modèle aéroélastique d'avion (5 modes, échantillonné à 128 Hz) dans
%      la bande 1-4 Hz :
%      - réponse du modèle de référence à un bruit blanc, comparaison de la
%        variance de sortie mesurée et théorique (équation de Lyapunov) ;
%      - gain et phase de la fonction de transfert du modèle discret ;
%      - estimation spectrale de la fonction de transfert par la méthode
%        de Welch (100 tirages), avec bruit de mesure (S/B = 5).
%
% Entrées :
%   ../data/DataBE2.mat : modèle d'état continu de référence sysref5 (ss).
%   Paramètres de la méthode de Welch réglables en tête de script : liste
%   des cas d'étude casEtude ({N, fenêtre, recouvrement}, dont le
%   périodogramme simple N = nt), cas par défaut casDefaut, option
%   executerTousLesCas, présence du bruit de mesure (listeBruitMesure),
%   nombre de tirages nTirages et export des figures (sauverFigures).
%
% Sorties :
%   figures (signaux temporels, autocorrélation, DSP, moyenne et écart
%   type du périodogramme pour nt = 512 et nt = 64, gain et phase, une
%   figure par cas d'étude de la méthode de Welch) et affichage dans la
%   console de la variance lue sur l'autocorrélation, de la puissance de
%   la sinusoïde, des statistiques du périodogramme, des variances de
%   sortie mesurée et théorique, puis, pour chaque cas d'étude de la
%   méthode de Welch, du biais et de l'écart type de l'estimée de la
%   fonction de transfert (tableau récapitulatif et figure de synthèse
%   lorsque plusieurs cas sont exécutés).
%
% Utilisation :
%   exécuter le script depuis n'importe quel répertoire (les chemins sont
%   relatifs à l'emplacement du script).
%   MATLAB R2018b ou plus récent (sgtitle).
%   Boîtes à outils : Signal Processing Toolbox (xcorr, hanning),
%   Control System Toolbox (c2d, lsim, dlyap, freqresp).
%   Fonction fournie par le cours (../lib) : defplot.

clear; close all; clc;

% Graine du générateur aléatoire : résultats reproductibles
rng(1);

% true : export des figures principales (PNG) dans ../figures
sauverFigures = false;

% Chemins relatifs à l'emplacement du script
racine = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(racine,'lib'));
addpath(fullfile(racine,'data'));

%% Paramètres de l'étude paramétrique de la méthode de Welch (sections 2.3 à 2.5)
% Chaque cas est défini par {N, fenêtre, taux de recouvrement} :
%   N       : nombre de points du périodogramme de base (longueur des
%             segments) ; [] signifie N = nt (périodogramme simple, une
%             seule fenêtre couvrant tout l'enregistrement) ;
%   fenêtre : 'hanning' ou 'rectangulaire' ;
%   taux    : recouvrement R exprimé en fraction de N (0, 0.5 ou 0.8).
casEtude = { ...
    {[],   'rectangulaire', 0  }, ...  % 1 : périodogramme simple (référence)
    {2048, 'rectangulaire', 0  }, ...  % 2 : effet de la fenêtre
    {2048, 'hanning',       0  }, ...  % 3
    {2048, 'hanning',       0.5}, ...  % 4 : effet du recouvrement
    {2048, 'hanning',       0.8}, ...  % 5
    {4096, 'hanning',       0.5}, ...  % 6 : effet de N
    {8192, 'hanning',       0.5}, ...  % 7
    {8192, 'hanning',       0.8}  ...  % 8 : meilleur compromis du compte rendu
    };

% Cas exécuté par défaut (meilleur compromis : N = 8192, R = 80 %, Hanning)
casDefaut = 8;

% true : exécuter tous les cas (une figure par cas, durée plus longue) ;
% false : exécuter uniquement le cas par défaut
executerTousLesCas = false;

% Présence du bruit de mesure (S/B = 5 en amplitude, section 2.5) :
% chaque cas est exécuté pour chaque valeur de la liste
% (false : sans bruit de mesure, section 2.4 ; true : avec bruit, section 2.5)
listeBruitMesure = [false true];

% Nombre de tirages aléatoires indépendants par cas
nTirages = 100;

if executerTousLesCas
    listeCasExecutes = 1:numel(casEtude);
else
    listeCasExecutes = casDefaut;
end

%% 1 Analyse spectrale par la technique du périodogramme

%% 1.1 Fonction d'autocorrélation d'un bruit pseudo-blanc gaussien
% Période d'échantillonnage
dt = 0.1;

% Nombre de points
nt = 512;

% Temps
T = 0:dt:(nt-1)*dt;

% Bruit pseudo-blanc gaussien, moyenne nulle, variance 2
u1 = sqrt(2)*randn(nt,1);

% Tracé du bruit en fonction du temps
figure
plot(T,u1);
title('Bruit pseudo-blanc gaussien (variance 2)');
xlabel('t (s)');
ylabel('u(t)');
xlim([0 nt*dt])

% Calcul de la fonction d'autocorrélation (fonction xcorr).
% Pour un vecteur de longueur nt, xcorr renvoie 2*nt-1 valeurs ; le
% décalage nul correspond à l'élément nt (milieu de la séquence).
phi = xcorr(u1);

% Tracé de la fonction d'autocorrélation (estimateur biaisé : division par nt)
figure
plot((-(nt-1):nt-1)*dt, phi/nt);
title("Fonction d'autocorrélation du bruit");
xlabel('\tau (s)');
ylabel('R_u(\tau)');

% Variance lue au décalage nul (élément nt de phi) et valeur théorique
var_lue = phi(nt)/nt;
fprintf('Variance lue sur l''autocorrélation (décalage nul) : %.4f (théorie : 2)\n', var_lue);
fprintf('Autocorrélation hors décalage nul : max |R_u| = %.4f (théorie : 0, écart type ~ 2/sqrt(nt) = %.4f)\n', ...
        max(abs(phi([1:nt-1 nt+1:end])))/nt, 2/sqrt(nt));
figAutocorr = gcf;

%% 1.2 Périodogramme d'un signal sinusoïdal non bruité
w  = 2.4;                 % fréquence de la sinusoïde (Hz)
u2 = sin(2*pi*w*T');

% Périodogramme de u2 (spectre recentré sur la fréquence nulle)
U2  = fft(u2);
U2  = [U2(nt/2+1:nt); U2(1:nt/2)];
Phi = (dt/nt)*abs(U2).^2;
f   = (-nt/2:nt/2-1)/(nt*dt);

% Tracé de la DSP
figure
plot(f,Phi);
title("DSP d'un signal sinusoïdal (périodogramme)");
xlabel('f (Hz)');
ylabel('DSP');

% Puissance du signal (valeur théorique A^2/2 = 0,5)
Pu = trapz(f,Phi);
fprintf('Puissance de la sinusoïde : %.4f (théorie : 0.5)\n', Pu);
[~, iMax] = max(Phi);
fprintf('Pics du périodogramme en f = +/- %.3f Hz (résolution 1/(nt*dt) = %.4f Hz)\n', ...
        abs(f(iMax)), 1/(nt*dt));
figSinus = gcf;

%% 1.3 Périodogramme d'un signal sinusoïdal bruité
u = u1 + u2;

% Tracé du signal en fonction du temps
figure
plot(T,u)
title('Signal sinusoïdal bruité');
xlabel('t (s)');
ylabel('u(t)');
xlim([0 nt*dt])

% Périodogramme de u
U   = fft(u);
U   = [U(nt/2+1:nt); U(1:nt/2)];
Phi = (dt/nt)*abs(U).^2;
f   = (-nt/2:nt/2-1)/nt/dt;

% Tracé de la DSP
figure
plot(f, Phi);
title("DSP d'un signal sinusoïdal bruité");
xlabel('f (Hz)');
ylabel('DSP');

%% Évaluation statistique du périodogramme sur 500 simulations
% Les deux cas demandés par l'énoncé (nt = 512 puis nt = 64 points) sont
% traités successivement dans une boucle ; chaque cas produit une figure
% (moyenne et écart type du périodogramme).
listeNt     = [512 64];   % nombres de points étudiés
nSimulations = 500;       % nombre de réalisations du bruit blanc
figStat     = gobjects(1, numel(listeNt));

for nt = listeNt

    T = 0:dt:(nt-1)*dt;

    Phin = zeros(nSimulations,nt);

    for i = 1:nSimulations
        u = sin(2*pi*2.4*T') + sqrt(2)*randn(nt,1);

        U   = fft(u);
        U   = [U(nt/2+1:nt); U(1:nt/2)];
        Phi = (dt/nt)*abs(U).^2;

        Phin(i,:) = Phi';
    end

    f = (-nt/2:nt/2-1)/nt/dt;

    % Moyenne et écart type de la DSP (sur les simulations)
    Phim = mean(Phin,1);
    Phiv = std(Phin,0,1);

    % Statistiques chiffrées : points de bruit seul (|f| < 2 Hz, loin de
    % la raie) et point le plus proche de la raie à 2,4 Hz.
    % Théorie pour le bruit blanc : moyenne = écart type = sigma^2*dt = 0,2
    iBruit = abs(f) < 2;
    [~, iRaie] = min(abs(f - 2.4));
    fprintf(['nt = %3d : bruit seul, moyenne = %.3f, écart type = %.3f (théorie 0.2 et 0.2) ; ' ...
             'raie (f = %.3f Hz), moyenne = %.3f, écart type = %.3f\n'], ...
            nt, mean(Phim(iBruit)), mean(Phiv(iBruit)), f(iRaie), Phim(iRaie), Phiv(iRaie));

    figStat(nt == listeNt) = figure;

    % Tracé de la moyenne de la DSP
    subplot(2,1,1)
    plot(f, Phim);
    hold on
    yline(2*dt, '--r', 'Bruit : \sigma^2\Deltat = 0,2', 'LabelHorizontalAlignment', 'left');
    title(sprintf('Moyenne du périodogramme (%d simulations, nt = %d)', nSimulations, nt));
    xlabel('f (Hz)');
    ylabel('DSP');

    % Tracé de l'écart type de la DSP
    subplot(2,1,2)
    plot(f, Phiv);
    title(sprintf('Écart type du périodogramme (%d simulations, nt = %d)', nSimulations, nt));
    xlabel('f (Hz)');
    ylabel('DSP');
end

%% 2 Identification des modes de flottement par une méthode spectrale

% Chargement des données (modèle de référence sysref5)
load(fullfile(racine,'data','DataBE2.mat'), 'sysref5');

%% 2.1 Réponse du modèle de référence à une excitation bruit blanc
% Période d'échantillonnage
dt = 1/128;

% Temps
T = 0:dt:128;

% Nombre de points
nt = length(T);

% Sollicitation bruit pseudo-blanc, densité spectrale = 1
U = randn(nt,1)/sqrt(dt);

figure
plot(T,U);
title('Sollicitation : bruit pseudo-blanc de densité spectrale unité');
xlabel('t (s)');
ylabel('U');
xlim([0 nt*dt])

% Modèle de référence continu
sysrefc = sysref5;

% Modèle de référence discret
sysrefd = c2d(sysrefc,dt);

% Simulation temporelle
Y = lsim(sysrefd,U,T);

figure
plot(T,Y);
title('Réponse du modèle de référence au bruit pseudo-blanc');
xlabel('t (s)');
ylabel('Y');
xlim([0 nt*dt])

% Variance de la sortie
sigy2 = var(Y);

% Variance théorique (équation de Lyapunov discrète, fonction dlyap) :
% A*P*A' - P + B*Q*B' = 0 avec Q = 1/dt, puis Py = C*P*C' + D*Q*D'
P  = dlyap(sysrefd.a, sysrefd.b*sysrefd.b'/dt);
Py = sysrefd.c*P*sysrefd.c' + sysrefd.d*(1/dt)*sysrefd.d';

fprintf('Variance de la sortie : mesurée = %.2f, théorique = %.2f (écart relatif %.1f %%)\n', ...
        sigy2, Py, 100*(sigy2-Py)/Py);
figReponse = gcf;

%% 2.2 Gain et phase de la fonction de transfert du modèle de référence
% Bande de fréquence d'analyse (Hz)
Flim = [1 4];

% Grille de fréquences
freq0 = Flim(1):0.01:Flim(2);

% Réponse fréquentielle du modèle discret de référence
% (freqresp attend des pulsations en rad/s)
omega  = 2*pi*freq0;
tfsysd = squeeze(freqresp(sysrefd, omega));

% Gain de la fonction de transfert
gainsysd = abs(tfsysd);

% Phase de la fonction de transfert (en degrés)
phasesysd = 180/pi * unwrap(angle(tfsysd));

% Modes du modèle de référence (fréquences propres et amortissements)
[wn, zeta] = damp(sysrefc);
modes = unique(round([wn/(2*pi), zeta], 6), 'rows');
fprintf('Modes du modèle de référence :\n');
for i = 1:size(modes,1)
    fprintf('   f = %.3f Hz, amortissement = %.4f\n', modes(i,1), modes(i,2));
end

figure

% Tracé du gain de la fonction de transfert (échelle linéaire)
defplot(2,1,1,1)
plot(freq0,gainsysd,'r')
hold on
ylabel('Gain');
title('Fonction de transfert du modèle de référence discret');

% Tracé de la phase de la fonction de transfert (en degrés)
defplot(2,1,2,1)
plot(freq0,phasesysd,'r')
hold on
ylabel('Phase (°)');
xlabel('f (Hz)');
figReference = gcf;

%% 2.3 Estimation spectrale de la fonction de transfert par la méthode de Welch
% Les paramètres de la méthode de Welch sont définis par les cas d'étude
% de la section « Paramètres de l'étude paramétrique » en tête de script.
% Chaque cas exécuté produit une figure : les estimées de chaque tirage
% (en cyan), le modèle de référence (en rouge) et l'estimée moyenne (en
% bleu), avec le nombre de fenêtres utilisées par la méthode de Welch.

% Nombre de points d'un enregistrement de 128 s à 128 Hz
ntMesure = length(0:dt:128);

% Tableau des résultats : une ligne par couple (cas, bruit de mesure)
resultats = [];
figWelch  = gobjects(0);
nomsWelch = {};

for avecBruitMesure = listeBruitMesure
for c = listeCasExecutes

    % Lecture des paramètres du cas courant
    parametresCas = casEtude{c};
    [N, nomFenetre, tauxR] = parametresCas{:};
    if isempty(N)
        N = ntMesure;   % périodogramme simple : une seule fenêtre de nt points
    end

    % Fenêtre de pondération (Hanning ou rectangulaire)
    if strcmpi(nomFenetre, 'hanning')
        WP = hanning(N);
    else
        WP = ones(N,1);
    end

    % Nombre de points de recouvrement
    R = round(tauxR*N);

    % Description du cas (titre de la figure et affichage console)
    descriptionCas = sprintf('Cas %d : N = %d, fenêtre %s, recouvrement %d %%', ...
                             c, N, nomFenetre, round(100*tauxR));
    if avecBruitMesure
        descriptionCas = [descriptionCas, ', avec bruit de mesure (S/B = 5)'];
    else
        descriptionCas = [descriptionCas, ', sans bruit de mesure'];
    end
    fprintf('%s\n', descriptionCas);

    hfreqs = [];    % estimées de la fonction de transfert (une ligne par tirage)

    figure('Position', [100 100 900 650])

    % Boucle sur les tirages aléatoires
    for k = 1:nTirages

        % Simulation des mesures
        T  = 0:dt:128;
        nt = length(T);

        % Sollicitation bruit pseudo-blanc, densité spectrale = 1
        U = randn(nt,1)/sqrt(dt);

        % Réponse du modèle de référence
        Y = lsim(sysrefd,U,T);

        % Simulation du bruit de mesure : bruit pseudo-blanc, S/B = 5
        % (écart type du bruit = écart type théorique de la sortie / 5)
        if avecBruitMesure
            Y = Y + sqrt(Py/25)*randn(nt,1);
        end

        % Méthode de Welch
        % Indices des points dans la fenêtre glissante
        ij = 1:N;

        PUU = zeros(N,1);
        PUY = zeros(N,1);

        % Facteur de normalisation de la fenêtre de pondération
        UU = sum(WP.^2)/length(WP);

        while 1
            % Périodogramme des points d'indice ij situés dans la fenêtre glissante
            % Transformée de Fourier de l'entrée pondérée
            FU = fft(U(ij).*WP);

            % Transformée de Fourier de la sortie pondérée
            FY = fft(Y(ij).*WP);

            % Densité spectrale de l'entrée
            PUU = PUU + abs(FU).^2*dt/(N*UU);

            % Densité spectrale croisée entrée-sortie
            PUY = PUY + (conj(FU).*FY)*dt/(N*UU);

            % Déplacement des points de la fenêtre glissante
            ij = ij + N - R;

            % Fin du moyennage des périodogrammes lorsque tous les points ont
            % été traités
            if max(ij) > nt, break; end
        end

        % Estimation spectrale (identification non paramétrique) de la
        % fonction de transfert
        Hfreq = PUY./PUU;

        % Fréquences des points de la fonction de transfert (de 0 à 1/dt)
        Freq = (0:N-1)/dt/N;

        % Sélection des points situés dans la bande de fréquence d'analyse
        Jlim  = find(Flim(1) <= Freq & Freq <= Flim(2));
        freq  = Freq(Jlim);
        hfreq = Hfreq(Jlim);

        hfreqs(k,:) = hfreq.'; %#ok<AGROW>

        % Réponse du modèle de référence aux fréquences estimées (calculée
        % une seule fois par cas) et sa phase continue (rad)
        if k == 1
            href    = squeeze(freqresp(sysrefd, 2*pi*freq)).';
            phiRef  = unwrap(angle(href));
        end

        % Tracé du gain de l'estimée de la fonction de transfert
        defplot(2,1,1,1)
        hTirage = plot(freq,abs(hfreq),'c');
        hold on

        % Tracé de la phase de l'estimée de la fonction de transfert
        % La phase n'est définie qu'à 360° près : chaque estimée est tracée
        % avec la détermination la plus proche de la phase de référence
        % (un unwrap tirage par tirage crée des sauts de 360° près de
        % l'antirésonance à 1,55 Hz, où le gain est presque nul)
        defplot(2,1,2,1)
        plot(freq,180/pi*(phiRef + angle(hfreq.'./href)),'c');
        hold on
    end

    % Tracé du gain de l'estimée moyenne et du modèle de référence (tracé
    % en dernier, en pointillés, pour rester visible)
    defplot(2,1,1,1)
    hMoy = plot(freq,abs(mean(hfreqs,1)),'b','LineWidth',1.2);
    hold on
    hRef = plot(freq0,gainsysd,'r--','LineWidth',1.2);
    ylabel('Gain');
    legend([hTirage hMoy hRef], {sprintf('Estimées (%d tirages)', nTirages), ...
           'Estimée moyenne', 'Modèle de référence'}, 'Location', 'northeast');

    % Écriture du nombre de fenêtres de la méthode de Welch
    Pf = floor((nt-N)/(N-R)) + 1;
    text(0.02,0.9,['Nombre de fenêtres = ',num2str(Pf)],'Units','normalized');

    % Tracé de la phase de l'estimée moyenne et du modèle de référence
    % (axe limité autour de la phase de référence)
    defplot(2,1,2,1)
    plot(freq,180/pi*(phiRef + angle(mean(hfreqs,1)./href)),'b','LineWidth',1.2)
    hold on
    plot(freq0,phasesysd,'r--','LineWidth',1.2)
    ylim([min(phasesysd)-200, max(phasesysd)+100]);
    ylabel('Phase (°)');
    xlabel('f (Hz)');

    % Titre général de la figure (description du cas)
    sgtitle(descriptionCas, 'FontSize', 10);

    % Indicateurs de qualité de l'identification dans la bande 1-4 Hz,
    % calculés par rapport au modèle de référence aux fréquences estimées :
    %   biais      : moyenne sur f de |moyenne des estimées - H| / |H|
    %   écart type : moyenne sur f de l'écart type des estimées / |H|
    hmoy       = mean(hfreqs,1);
    biaisRel   = mean(abs(hmoy - href)./abs(href));
    ecartRel   = mean(sqrt(mean(abs(hfreqs - hmoy).^2,1))./abs(href));
    erreurRel  = mean(sqrt(mean(abs(hfreqs - href).^2,1))./abs(href));
    fprintf(['   fenêtres = %d, résolution = %.4f Hz (%d points dans 1-4 Hz) : ' ...
             'biais = %.1f %%, écart type = %.1f %%, erreur quadratique = %.1f %%\n'], ...
            Pf, 1/(N*dt), numel(freq), 100*biaisRel, 100*ecartRel, 100*erreurRel);
    resultats = [resultats; c, N, strcmpi(nomFenetre,'hanning'), tauxR, avecBruitMesure, ...
                 Pf, 1/(N*dt), biaisRel, ecartRel, erreurRel]; %#ok<AGROW>
    figWelch(end+1) = gcf; %#ok<SAGROW>
    if avecBruitMesure, suffixe = 'avec_bruit'; else, suffixe = 'sans_bruit'; end
    nomsWelch{end+1} = sprintf('welch_cas%d_%s', c, suffixe); %#ok<SAGROW>
end
end

%% Synthèse de l'étude paramétrique (sections 2.4 et 2.5)
fprintf('\nSynthèse de la méthode de Welch (%d tirages, bande 1-4 Hz)\n', nTirages);
fprintf('%4s %6s %10s %6s %8s %9s %8s %9s %11s %9s\n', 'cas', 'N', 'fenêtre', 'R', ...
        'bruit', 'fenêtres', 'df (Hz)', 'biais', 'écart type', 'erreur');
nomsFenetre = {'rect.', 'hanning'};
nomsBruit   = {'non', 'S/B=5'};
for i = 1:size(resultats,1)
    r = resultats(i,:);
    fprintf('%4d %6d %10s %5d%% %8s %9d %8.4f %8.1f%% %10.1f%% %8.1f%%\n', r(1), r(2), ...
            nomsFenetre{r(3)+1}, round(100*r(4)), nomsBruit{r(5)+1}, r(6), r(7), ...
            100*r(8), 100*r(9), 100*r(10));
end

% Figure de synthèse lorsque plusieurs cas sont exécutés
figSynthese = [];
if numel(listeCasExecutes) > 1
    figSynthese = figure('Position', [100 100 900 600]);
    etiquettes  = cell(1, numel(listeCasExecutes));
    for i = 1:numel(listeCasExecutes)
        p = casEtude{listeCasExecutes(i)};
        if isempty(p{1}), nTxt = 'nt'; else, nTxt = num2str(p{1}); end
        if strcmpi(p{2}, 'hanning'), fTxt = 'Han'; else, fTxt = 'Rect'; end
        etiquettes{i} = sprintf('%d: %s %s %d%%', listeCasExecutes(i), nTxt, fTxt, round(100*p{3}));
    end
    grandeurs = {8, 'Biais relatif (%)'; 9, 'Écart type relatif (%)'};
    for g = 1:2
        subplot(2,1,g)
        valeurs = zeros(numel(listeCasExecutes), numel(listeBruitMesure));
        for j = 1:numel(listeBruitMesure)
            lignes = resultats(:,5) == listeBruitMesure(j);
            valeurs(:,j) = 100*resultats(lignes, grandeurs{g,1});
        end
        bar(categorical(etiquettes, etiquettes), valeurs);
        set(gca, 'YScale', 'log');
        ylim([10^floor(log10(min(valeurs(:)))), 10^ceil(log10(max(valeurs(:))))]);
        ylabel(grandeurs{g,2});
        grid on
        legend(nomsBruit(listeBruitMesure+1), 'Location', 'northeast');
        if g == 1
            title('Méthode de Welch : biais et écart type de l''estimée (bande 1-4 Hz)');
        else
            xlabel('Cas : N, fenêtre, recouvrement');
        end
    end
end

%% Export des figures principales (optionnel)
if sauverFigures
    dossierFigures = fullfile(racine, 'figures');
    if ~exist(dossierFigures, 'dir'), mkdir(dossierFigures); end
    listeFig = [{figAutocorr, 'autocorrelation_bruit'; figSinus, 'periodogramme_sinus'; ...
                 figStat(1), 'stat_periodogramme_nt512'; figStat(2), 'stat_periodogramme_nt64'; ...
                 figReponse, 'reponse_modele_reference'; figReference, 'fonction_transfert_reference'}; ...
                 [num2cell(figWelch(:)), nomsWelch(:)]];
    if ~isempty(figSynthese)
        listeFig(end+1,:) = {figSynthese, 'synthese_welch'};
    end
    for i = 1:size(listeFig,1)
        exportgraphics(listeFig{i,1}, fullfile(dossierFigures, [listeFig{i,2} '.png']), 'Resolution', 110);
    end
    fprintf('\n%d figures enregistrées dans %s\n', size(listeFig,1), dossierFigures);
end
