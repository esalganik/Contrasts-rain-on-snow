%% A02_floe_trajectories - Arctic floe trajectories (plotting only)
% Input: output/trajectories.mat from A01_backtrajectories.
% Dashed: OSI SAF M3 reconstruction; solid: observed buoy GPS.
% Circle: 1 April; diamond: first GPS fix; square: last GPS fix.
% Requires M_Map; coastline is optional. No bathymetry background.
clear; close all; clc
root=fileparts(mfilename('fullpath'));
inputFile=fullfile(root,'output','trajectories.mat');
assert(isfile(inputFile),'Missing %s. Run A01 first.',inputFile);
S=load(inputFile,'Traj','floeNames');
Traj=S.Traj; floeNames=string(S.floeNames(:));
assert(all(ismember({'Date','lat','lon','floe','source'}, ...
    Traj.Properties.VariableNames)),'Unexpected A01 output columns.');
assert(exist('m_proj','file')~=0 && exist('m_ll2xy','file')~=0, ...
    'M_Map must be on the MATLAB path.');
outDir=fullfile(root,'figures');
if ~isfolder(outDir), mkdir(outDir); end

% Figure settings: restrained track widths; clearly visible map box and geographic grid.
figureSize=[8.5 6.6];             % inches (not an oversized 11.5-inch plot)
reconstructionWidth=1.9;         % pt, dashed OSI SAF
observationWidth=2.2;            % pt, solid GPS
colors=[231 157 176; ...   % Floe 1: pink   #E79DB0
        143 132 174; ...   % Floe 2: purple #8F84AE
        105 184 137] / 255; % Floe 3: green  #69B889
labels={'Floe 1 (P326)','Floe 2 (P333)','Floe 3 (P323)'};

% Use a north-polar stereographic projection, then crop in projected space.
m_proj('stereographic','lat',90,'long',0,'radius',15,'rectbox','on');
[xall,yall]=m_ll2xy(Traj.lon,Traj.lat,'clip','off');
assert(all(isfinite(xall)&isfinite(yall)),'Invalid projected positions.');
span=max([range(xall),range(yall)]);
margin=0.105*span;
xl=[min(xall)-margin max(xall)+margin];
yl=[min(yall)-margin max(yall)+margin];

fig=figure('Color','w','Units','inches','Position',[1 1 figureSize], ...
    'Renderer','opengl');
ax=axes('Parent',fig,'Position',[0.085 0.22 0.83 0.69]);
hold(ax,'on');

% Land and coastline only (no bathymetry).
if exist('m_gshhs_i','file')~=0
    try
        m_gshhs_i('patch',[0.86 0.86 0.86],'edgecolor','none');
        m_gshhs_i('color',[0.69 0.69 0.69],'linewi',0.35);
    catch ME
        warning('A01_map:Coastline','Detailed coastline unavailable: %s',ME.message);
    end
elseif exist('m_coast','file')~=0
    m_coast('patch',[0.86 0.86 0.86],'edgecolor','none');
end

% Sparse projected latitude/longitude curves; avoid M_Map's border labels.
gridColor=[0.67 0.67 0.67];
for latitude=[82 84 86]
    lonSample=linspace(-70,70,1001);
    [gx,gy]=m_ll2xy(lonSample,latitude*ones(size(lonSample)),'clip','off');
    plot(ax,gx,gy,':','Color',gridColor,'LineWidth',0.75,'HandleVisibility','off');
    k=find(gx>xl(1)+0.035*span & gx<xl(2)-0.02*span & ...
           gy>yl(1)+0.04*span & gy<yl(2)-0.04*span);
    if ~isempty(k)
        [~,q]=min(gx(k)); idx=k(q);
        text(ax,gx(idx)+0.007*span,gy(idx)+0.012*span, ...
            sprintf('%d°N',latitude),'FontName','Arial', ...
            'FontSize',8,'Color',[0.39 0.39 0.39], ...
            'Clipping','on','BackgroundColor','w','Margin',0.3);
    end
end
for longitude=[-20 0 20]
    latSample=linspace(78,90,1001);
    [gx,gy]=m_ll2xy(longitude*ones(size(latSample)),latSample,'clip','off');
    plot(ax,gx,gy,':','Color',gridColor,'LineWidth',0.75,'HandleVisibility','off');
    k=find(gx>xl(1)+0.04*span & gx<xl(2)-0.04*span & ...
           gy>yl(1)+0.04*span & gy<yl(2)-0.04*span);
    if ~isempty(k)
        [~,q]=min(gy(k)); idx=k(q);
        if longitude<0, name=sprintf('%d°W',abs(longitude));
        elseif longitude>0, name=sprintf('%d°E',longitude);
        else, name='0°'; end
        text(ax,gx(idx),gy(idx)+0.008*span,name,'FontName','Arial', ...
            'FontSize',8,'Color',[0.39 0.39 0.39], ...
            'HorizontalAlignment','center','Clipping','on', ...
            'BackgroundColor','w','Margin',0.3);
    end
end

% Floe paths and chronological markers.
for i=1:numel(floeNames)
    T=sortrows(Traj(string(Traj.floe)==floeNames(i),:),'Date');
    assert(~isempty(T),'Missing data for %s',floeNames(i));
    j=find(string(T.source)=="gps_buoy",1,'first');
    assert(~isempty(j) && j>1,'Missing GPS transition: %s',floeNames(i));
    [x,y]=m_ll2xy(T.lon,T.lat,'clip','off');
    % Retain the earlier, readable trajectory widths.
    plot(ax,x(1:j),y(1:j),':','Color',colors(i,:), ...
        'LineWidth',reconstructionWidth);
    plot(ax,x(j:end),y(j:end),'-','Color',colors(i,:), ...
        'LineWidth',observationWidth);
    plot(ax,x(1),y(1),'o','MarkerSize',7.4,'MarkerEdgeColor','k', ...
        'MarkerFaceColor',colors(i,:),'LineWidth',1.0);
    plot(ax,x(j),y(j),'d','MarkerSize',8.0,'MarkerEdgeColor',colors(i,:), ...
        'MarkerFaceColor','w','LineWidth',1.9);
    plot(ax,x(end),y(end),'s','MarkerSize',7.4,'MarkerEdgeColor','k', ...
        'MarkerFaceColor',colors(i,:),'LineWidth',1.0);
    dx=[0.016 0.012 0.015]; dy=[0.023 0.021 0.02];
    text(ax,x(1)+dx(i)*span,y(1)+dy(i)*span,labels{i}, ...
        'FontName','Arial','FontSize',9.5,'FontWeight','bold', ...
        'Color',colors(i,:),'VerticalAlignment','bottom','Clipping','on');
end

axis(ax,'equal'); xlim(ax,xl); ylim(ax,yl);
set(ax,'Box','on','LineWidth',1.25,'XColor',[0.25 0.25 0.25], ...
    'YColor',[0.25 0.25 0.25],'XTick',[],'YTick',[], ...
    'Layer','top','FontName','Arial');

% Compact graphical key, two rows, below map: no oversized text-only legend.
keyAx=axes('Parent',fig,'Position',[0.105 0.035 0.79 0.135], ...
    'Visible','off','XLim',[0 100],'YLim',[0 2]);
hold(keyAx,'on'); keyColor=[0.18 0.18 0.18];
plot(keyAx,[4 16],[1.55 1.55],':','Color',keyColor, ...
    'LineWidth',reconstructionWidth);
text(keyAx,19,1.55,'OSI SAF reconstruction', ...
    'FontName','Arial','FontSize',8.8,'VerticalAlignment','middle');
plot(keyAx,[55 67],[1.55 1.55],'-','Color',keyColor, ...
    'LineWidth',observationWidth);
text(keyAx,70,1.55,'GPS observations', ...
    'FontName','Arial','FontSize',8.8,'VerticalAlignment','middle');
plot(keyAx,9,0.42,'o','MarkerSize',7.4,'MarkerEdgeColor','k', ...
    'MarkerFaceColor',keyColor,'LineWidth',1.0);
text(keyAx,14,0.42,'Start (1 Apr)','FontName','Arial', ...
    'FontSize',8.8,'VerticalAlignment','middle');
plot(keyAx,43,0.42,'d','MarkerSize',8.0,'MarkerEdgeColor','k', ...
    'MarkerFaceColor','w','LineWidth',1.9);
text(keyAx,48,0.42,'First GPS fix','FontName','Arial', ...
    'FontSize',8.8,'VerticalAlignment','middle');
plot(keyAx,78,0.42,'s','MarkerSize',7.4,'MarkerEdgeColor','k', ...
    'MarkerFaceColor',keyColor,'LineWidth',1.0);
text(keyAx,83,0.42,'Last GPS fix','FontName','Arial', ...
    'FontSize',8.8,'VerticalAlignment','middle');

annotation(fig,'textbox',[0.10 0.947 0.80 0.045], ...
    'String','Sea-ice floe trajectories | April–August 2025', ...
    'Interpreter','none','EdgeColor','none', ...
    'FontName','Arial','FontSize',11,'HorizontalAlignment','center');
set(findall(fig,'Type','axes'),'Toolbar',[]);

outputFile=fullfile(outDir,'A02_floe_trajectories.png');
exportgraphics(fig,outputFile,'Resolution',300);
fprintf('Saved: %s\n',outputFile);
