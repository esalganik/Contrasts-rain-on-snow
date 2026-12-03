%% A01_backtrajectories - Daily floe backtrajectories using validated M3 method
% GPS interpolated to noon UTC; OSI SAF overlapping 48 h displacements.
% The M3 arithmetic and GPS preprocessing follow A04.
clear; close all; clc
root = fileparts(mfilename('fullpath'));
svp = fullfile(root,'data','SVP buoys');
drift = fullfile(root,'data','ice_drift_osisaf');
out = fullfile(root,'output');
if ~isfolder(out), mkdir(out); end

floeNames = ["Floe1_P326"; "Floe2_P333"; "Floe3_P323"];
ids = ["2025P326"; "2025P333"; "2025P323"];
gpsNames = ["2025P326_300534067527860_proc.csv"; ...
            "2025P333_300534067624300_proc.csv"; ...
            "2025P323_300534067521880_proc.csv"];
endDates = [datetime(2025,8,20); datetime(2025,8,23); datetime(2025,8,26)];
plotStart = datetime(2025,4,1,12,0,0);
plotEnd = datetime(2025,8,31,12,0,0);
flags = [20 21 22 30]; maxdist = 150;

% Index exact 48 h fields ending at noon.
N = dir(fullfile(drift,'ice_drift_nh_polstere-625_multi-oi_*.nc'));
assert(~isempty(N),'No OSI SAF drift files in %s. Run A00_download_OSISAF first.',drift);
files = containers.Map('KeyType','char','ValueType','any');
cache = containers.Map('KeyType','char','ValueType','any');
for k=1:numel(N)
    tok=regexp(N(k).name,'_(\d{12})-(\d{12})\.nc$','tokens','once');
    if isempty(tok), continue; end
    te=datetime(tok{2},'InputFormat','yyyyMMddHHmm');
    ts=datetime(tok{1},'InputFormat','yyyyMMddHHmm');
    if te-ts~=days(2)||hour(te)~=12||minute(te)~=0, continue; end
    key=daykey(te); assert(~isKey(files,key),'Duplicate field %s',key);
    files(key)=fullfile(N(k).folder,N(k).name);
end

Back=table(); Dgps=table();
for i=1:numel(ids)
    file=fullfile(svp,ids(i)+"_data",gpsNames(i));
    assert(isfile(file),'Missing GPS file: %s',file);
    G=readtable(file,'ReadVariableNames',false);
    t=datetime(G.Var1,'InputFormat','yyyy-MM-dd''T''HH:mm:ss');
    la=G.Var2; lo=G.Var3;
    good=~isnat(t)&isfinite(la)&isfinite(lo)&abs(la)<=90&abs(lo)<=180;
    t=t(good); la=la(good); lo=lo(good);
    [t,j]=sort(t); la=la(j); lo=lo(j);
    [t,j]=unique(t); la=la(j); lo=lo(j);
    assert(numel(t)>=2,'Insufficient GPS observations for %s',ids(i));
    a=max(dateshift(plotStart,'start','day'),dateshift(t(1),'start','day'));
    b=min(endDates(i),dateshift(t(end),'start','day'));
    d=(a:days(1):b)'+hours(12);
    x=seconds(t-t(1)); xq=seconds(d-t(1));
    glat=interp1(x,la,xq,'linear',NaN);
    glon=wrap(rad2deg(interp1(x,unwrap(deg2rad(lo)),xq,'linear',NaN)));
    left=interp1(x,x,xq,'previous',NaN); right=interp1(x,x,xq,'next',NaN);
    bad=right-left>86400; glat(bad)=NaN; glon(bad)=NaN;
    ok=isfinite(glat)&isfinite(glon);
    assert(any(ok),'No valid noon GPS for %s',ids(i));
    Date=d(ok); lat=glat(ok); lon=glon(ok);
    floe=repmat(floeNames(i),numel(Date),1);
    source=repmat("gps_buoy",numel(Date),1);
    GapStep=false(size(Date)); NearestStep=false(size(Date));
    obs=table(Date,lat,lon,floe,source,GapStep,NearestStep);
    Dgps=[Dgps;obs];

    % Keep GPS anchor only in observed data.
    t=Date(1); p=[lat(1),lon(1)];
    fprintf('Backtracking %s from %s\n',floeNames(i),string(t));
    Date=(t-days(1):-days(1):plotStart)';
    lat=nan(size(Date)); lon=lat;
    GapStep=false(size(Date)); NearestStep=false(size(Date));
    for k=1:numel(Date)
        [p,g,n]=advance(p,t,files,cache,flags,maxdist);
        assert(all(isfinite(p)),'No valid M3 drift for %s at %s',ids(i),string(t));
        lat(k)=p(1); lon(k)=p(2); GapStep(k)=logical(g); NearestStep(k)=logical(n);
        t=Date(k);
    end
    floe=repmat(floeNames(i),numel(Date),1);
    source=repmat("osisaf_backtrack",numel(Date),1);
    Back=[Back;table(Date,lat,lon,floe,source,GapStep,NearestStep)];
    fprintf('  Gap steps: %d; nearest steps: %d\n',nnz(GapStep),nnz(NearestStep));
end
Back=sortrows(Back,{'floe','Date'});
Dgps=sortrows(Dgps,{'floe','Date'});
Traj=sortrows([Back;Dgps],{'floe','Date'});
for i=1:numel(floeNames)
    T=Traj(Traj.floe==floeNames(i),:);
    assert(min(T.Date)==plotStart,'Incomplete start: %s',floeNames(i));
    assert(max(T.Date)==endDates(i)+hours(12),'Incomplete GPS end: %s',floeNames(i));
    assert(all(diff(T.Date)==days(1)),'Missing or duplicate days: %s',floeNames(i));
    assert(all(isfinite(T.lat)&isfinite(T.lon)),'Invalid coordinates');
    fprintf('%s: %s to %s, N = %d\n',floeNames(i),string(min(T.Date)),string(max(T.Date)),height(T));
end
method="M3_centered";
save(fullfile(out,'trajectories.mat'),'Traj','Back','Dgps','floeNames','plotStart','plotEnd','method');
writetable(Traj,fullfile(out,'trajectories.csv'));

%% Local functions
function [p,g,n]=advance(p0,t,files,cache,flags,maxdist)
 g=0; n=0; p=[NaN NaN];
    % A 24 h interval is bounded by the centers of two overlapping fields.
    % Evaluate midpoint-anchored projected displacement at a predicted midpoint.
    te=[t,t+days(1)];
    [x,y]=proj(p0(1),p0(2)); xy=[x y]; mid=xy;
    for it=1:2
        [v1,g1,n1]=fieldgap(mid,te(1),files,cache,flags,maxdist);
        [v2,g2,n2]=fieldgap(mid,te(2),files,cache,flags,maxdist);
        if any(~isfinite([v1 v2])), return; end
        v=-(v1+v2)/4; mid=xy+v/2;
        g=max(g,any([g1 g2])); n=max(n,any([n1 n2]));
    end
    [p(1),p(2)]=invproj(xy(1)+v(1),xy(2)+v(2));
end
function [v,g,n]=fieldgap(p,t,files,cache,flags,maxdist)
[v,n]=query(p,t,files,cache,flags,maxdist); g=0;
if all(isfinite(v)),return;end
[a,na]=query(p,t-days(1),files,cache,flags,maxdist);
[b,nb]=query(p,t+days(1),files,cache,flags,maxdist);
if all(isfinite([a b]))
    v=(a+b)/2;g=1;n=any([na nb]);
end
end
function [v,n]=query(p,t,files,cache,flags,maxdist)
v=[NaN NaN];n=0; key=daykey(t);
ck=key;
if ~isKey(cache,ck)
    Q=[];
    if isKey(files,key)
        f=files(key);
        A=squeeze(double(ncread(f,'lat'))); B=squeeze(double(ncread(f,'lon')));
        C=squeeze(double(ncread(f,'lat1'))); D=squeeze(double(ncread(f,'lon1')));
        S=squeeze(double(ncread(f,'status_flag')));
        assert(isequal(size(A),size(B),size(C),size(D),size(S)),'Unexpected field dimensions: %s',f);
        ok=isfinite(A)&isfinite(B)&isfinite(C)&isfinite(D)&abs(A)<=90&abs(C)<=90&abs(B)<=360&abs(D)<=360&ismember(S,flags);
        if nnz(ok)>=10
            A=A(ok);B=B(ok);C=C(ok);D=D(ok);
            [x0,y0]=proj(A,B); [x1,y1]=proj(C,D);
            X=(x0+x1)/2; Y=(y0+y1)/2;
            U=x1-x0; V=y1-y0;
            [Q.lat,Q.lon]=invproj(X,Y); Q.U=U; Q.V=V;
            Q.F1=scatteredInterpolant(X,Y,U,'linear','none');
            Q.F2=scatteredInterpolant(X,Y,V,'linear','none');
        end
    end
    cache(ck)=Q;
else,Q=cache(ck);end
if isempty(Q),return;end
u=Q.F1(p(1),p(2)); w=Q.F2(p(1),p(2));
if ~all(isfinite([u w]))
    [a,b]=invproj(p(1),p(2));
    [dd,j]=min(gc(a,b,Q.lat,Q.lon)); if dd>maxdist, return; end
    u=Q.U(j); w=Q.V(j); n=1;
end
v=[u w];
end
function key=daykey(t),key=datestr(t,'yyyymmddHHMM');end
function [x,y]=proj(a,b)
% Spherical north polar stereographic coordinates in km (not native OSI grid).
r=2*6371*tand((90-a)/2);x=r.*sind(b);y=-r.*cosd(b);
end
function [a,b]=invproj(x,y)
a=90-2*atand(hypot(x,y)/(2*6371));b=wrap(atan2d(x,-y));
end
function d=gc(a,b,c,e)
h=sin(deg2rad(c-a)/2).^2+cosd(a).*cosd(c).*sin(deg2rad(e-b)/2).^2;
d=6371*2*asin(sqrt(min(1,max(0,h))));d(~isfinite(a)|~isfinite(b)|~isfinite(c)|~isfinite(e))=NaN;
end
function b=wrap(b),b=mod(b+180,360)-180;end
