clear; close all; clc
n=64;
orders=[.2 .4 .6 .8 1];
dt=.0025;
times=(0:2000)*dt;
frames=unique([0:4:80,88:8:200,220:20:400,450:50:800,1000,1200,1600,2000])+1;
outdir=fullfile(fileparts(mfilename('fullpath')),'results_matlab');
if ~exist(outdir,'dir'), mkdir(outdir); end
S=cell(1,numel(orders));
r=cell(1,numel(orders));
peak=zeros(1,numel(orders));
for j=1:numel(orders)
    s=orders(j);
    [r{j},M,A,b]=assemble(n,s,16);
    L=chol(M+dt*A,'lower');
    U=zeros(n+1,numel(times));
    for k=2:numel(times)
        U(1:n,k)=L'\(L\(M*U(1:n,k-1)+dt*b));
    end
    assert(all(~isnan(U(:)) & ~isinf(U(:))))
    assert(min(U(:))>-1e-8)
    assert(all(diff(U(1,:))>=-1e-10))
    S{j}=U;
    exact=(1-r{j}.^2).^s/(4^s*gamma(1+s)^2);
    peak(j)=exact(1);
    steady=[A\b;0];
    e=steady(1:n)-exact(1:n);
    fprintf('s=%g, u(0.2,0)=%g, u(5,0)=%g, stationary error=%g\n',s,U(1,81),U(1,end),sqrt((e'*M*e)/(exact(1:n)'*M*exact(1:n))));
end
rv=unique([linspace(0,.92,25),1-(1-linspace(0,1,18)).^2*.08]);
[RR,TT]=meshgrid(rv,linspace(0,2*pi,49));
X=RR.*cos(TT); Y=RR.*sin(TT);
for normalized=[false true]
    f=figure('Color','w','Position',[30 60 1600 400]);
    tl=tiledlayout(f,1,5,'Padding','compact','TileSpacing','compact');
    ax=gobjects(1,5); h=gobjects(1,5);
    if normalized
        zmax=1; scale=peak; ticks=[0 .5 1];
        name='forced_diffusion_3d_normalized.gif';
        prefix='surfaces_normalized';
    else
        zmax=.92; scale=ones(1,5); ticks=[0 .4 .8];
        name='forced_diffusion_3d.gif';
        prefix='surfaces';
    end
    for j=1:5
        ax(j)=nexttile(tl,j);
        Z=zeros(size(RR));
        h(j)=surf(ax(j),X,Y,Z,Z,'EdgeColor','none');
        axis(ax(j),[-1 1 -1 1 0 zmax]);
        ax(j).XTick=[-1 0 1]; ax(j).YTick=[-1 0 1]; ax(j).ZTick=ticks;
        clim(ax(j),[0 zmax]); view(ax(j),-55,27); pbaspect(ax(j),[1 1 .85]);
        xlabel(ax(j),'x'); ylabel(ax(j),'y'); title(ax(j),sprintf('s = %g',orders(j)));
    end
    colormap(f,parula(256));
    cb=colorbar(ax(5)); cb.Layout.Tile='east';
    if normalized, cb.Label.String='u/u_\infty(0)'; else, cb.Label.String='u'; end
    for q=1:numel(frames)
        k=frames(q);
        for j=1:5
            Z=interp1(r{j},S{j}(:,k),RR,'linear')/scale(j);
            set(h(j),'ZData',Z,'CData',Z);
        end
        title(tl,sprintf('t = %.3f',times(k))); drawnow
        writegif(f,fullfile(outdir,name),q==1,q==numel(frames));
        if k==201 || k==2001
            exportgraphics(f,fullfile(outdir,sprintf('%s_t%g.png',prefix,times(k))),'Resolution',180);
        end
    end
    close(f)
end
x=linspace(-1,1,801);
f=figure('Color','w','Position',[50 50 850 540]);
ax=axes(f); hold(ax,'on'); colors=parula(5); h=gobjects(1,5);
for j=1:5
    h(j)=plot(ax,x,zeros(size(x)),'LineWidth',2,'Color',colors(j,:));
end
axis(ax,[-1 1 0 .95]); xlabel(ax,'x'); ylabel(ax,'u(t,x,0)');
legend(ax,h,compose('s = %g',orders),'Location','northoutside','NumColumns',5,'Box','off'); grid(ax,'on');
for q=1:numel(frames)
    k=frames(q);
    for j=1:5
        set(h(j),'YData',interp1(r{j},S{j}(:,k),abs(x)));
    end
    title(ax,sprintf('t = %.3f',times(k))); drawnow
    writegif(f,fullfile(outdir,'forced_diffusion_profiles.gif'),q==1,q==numel(frames));
    if k==201 || k==2001
        exportgraphics(f,fullfile(outdir,sprintf('profiles_t%g.png',times(k))),'Resolution',180);
    end
end
close(f)

function [r,M,A,b]=assemble(n,s,nq)
    k=(1:nq-1)'; beta=k./sqrt(4*k.^2-1);
    [E,D]=eig(diag(beta,1)+diag(beta,-1)); [z,ix]=sort(diag(D));
    z=(z+1)/2; w=E(1,ix)'.^2;
    r=1-(1-linspace(0,1,n+1)').^2;
    M=zeros(n+1); A=M; b=zeros(n+1,1);
    [Q,V]=ndgrid(z,z); W=w*w'; Q=Q(:); V=V(:); W=W(:);
    if s<1, C=s*4^s*gamma(1+s)/(pi*gamma(1-s)); end
    for i=1:n
        a=r(i); hi=r(i+1)-a; ids=i:i+1; x=a+hi*z;
        P=[1-z,z]; ww=2*pi*hi*w.*x;
        M(ids,ids)=M(ids,ids)+P'*(ww.*P); b(ids)=b(ids)+P'*ww;
        if s==1
            A(ids,ids)=A(ids,ids)+pi*(r(i+1)^2-a^2)/hi^2*[1 -1;-1 1];
            continue
        end
        H=series(1-s,-s,x.^2);
        ext=C*pi/s*H./(1-x.^2).^(2*s);
        A(ids,ids)=A(ids,ids)+P'*((ww.*ext).*P);
        p=1/(2-2*s); xx=a+hi*Q; d=hi*Q.*V.^p; yy=xx-d;
        jac=hi^2*Q*p.*V.^(p-1);
        fac=C*(2*pi)^2*xx.*yy.*xx.^(2*s)./(xx+yy).^(1+2*s).*series(-s,-s,(yy./xx).^2);
        val=sum(W.*jac.*fac.*d.^(1-2*s))/hi^2;
        A(ids,ids)=A(ids,ids)+val*[1 -1;-1 1];
        for j=1:i-1
            c=r(j); hj=r(j+1)-c;
            if j==i-1
                xx=[a+hi*Q;a+hi*Q.*V]; yy=[a-hj*Q.*V;a-hj*Q];
                X=[Q;Q.*V]; Y=[1-Q.*V;1-Q]; weights=repmat(W*hi*hj.*Q,2,1);
                idx=[j,i,i+1]; G=[Y-1,1-X-Y,X];
            else
                X=Q; Y=V; xx=a+hi*X; yy=c+hj*Y; weights=W*hi*hj;
                idx=[j,j+1,i,i+1]; G=[Y-1,-Y,1-X,X];
            end
            d=xx-yy;
            fac=C*(2*pi)^2*xx.*yy.*xx.^(2*s)./(xx+yy).^(1+2*s).*series(-s,-s,(yy./xx).^2).*d.^(-1-2*s);
            A(idx,idx)=A(idx,idx)+G'*((weights.*fac).*G);
        end
    end
    M=M(1:n,1:n); A=A(1:n,1:n); b=b(1:n);
end

function H=series(a,b,z)
    H=zeros(size(z));
    z=min(max(z,0),1);
    delta=1-a-b;
    mask=z<=0.75;
    H(mask)=hypergeom_series(a,b,1,z(mask));
    zz=1-z(~mask);
    if ~isempty(zz)
        if abs(delta-round(delta))<1e-12
            error('The selected order requires a different hypergeometric continuation.');
        end
        coef1=gamma(delta)/(gamma(1-a)*gamma(1-b));
        coef2=gamma(-delta)/(gamma(a)*gamma(b));
        H(~mask)=coef1*hypergeom_series(a,b,1-delta,zz) ...
            +coef2*zz.^delta.*hypergeom_series(1-a,1-b,1+delta,zz);
    end
end

function H=hypergeom_series(a,b,c,z)
    H=ones(size(z));
    if isempty(z), return; end
    T=H;
    for k=1:1000
        T=T.*z*((a+k-1)*(b+k-1)/((c+k-1)*k));
        H=H+T;
        if max(abs(T))<1e-14, break; end
    end
end

function writegif(f,name,first,last)
    [im,map]=rgb2ind(frame2im(getframe(f)),256);
    delay=.16; if first, delay=.65; elseif last, delay=1.4; end
    if first
        imwrite(im,map,name,'gif','LoopCount',Inf,'DelayTime',delay);
    else
        imwrite(im,map,name,'gif','WriteMode','append','DelayTime',delay);
    end
end
