clear;
close all;

cMax = 0.5;
nc= 21;
nk = 41;
kh = linspace(0,pi,nk);

% 1D RK2U2
cflx = linspace(0,cMax,nc);
Gnorm = AmpFact_RK2U2(cflx, zeros(nc), kh, 1);
Gmax = max(Gnorm,[],2);

figure;
plot(cflx, Gmax, "LineWidth", 1.2);
hold on;
plot(cflx, ones(nc), "r--", "LineWidth", 1.2);
hold off
title("Max. Amp. Factor over 0 < kh < Pi")
xlabel("cfl")
ylabel("|G|")

cflx = [0.1 0.2 0.3 0.4 0.45 0.5];
Gnorm = AmpFact_RK2U2(cflx, zeros(nc), kh, 1);

figure;
for i = 1:size(cflx,2)
    plot(kh, Gnorm(i,:), "DisplayName", sprintf("%.2f", cflx(i)), "LineWidth", 1.2);
    hold on;
end
fplot(1, [0 pi], "r--", "DisplayName", "G=1", "LineWidth", 1.2);
hold off;
legend("Location", "northeast");
title("Amp. Factor against kh for Different CFLs")
xlabel("kh")
ylabel("|G|")
set(gca,'XTick',0:pi/4:pi)
set(gca,'XTickLabel',{'0','\pi/4','\pi/2','3\pi/4','\pi'}, "FontSize", 12)

% 2D RK2U2
cflx = linspace(0,cMax,nc);
cfly = linspace(0,cMax,nc);
[Cx,Cy,Kh] = meshgrid(cflx,cfly,kh);
Gnorm = AmpFact_RK2U2(Cx, Cy, Kh, 2);
Gmax = max(Gnorm,[],3);

figure;
[a,b] = contour(Cx(:,:,1),Cy(:,:,1),Gmax,linspace(0,2,21),"b");
clabel(a,b,"FontSize", 12);
title("Max. Amp. Factor over 0 < kh < Pi")
xlabel("cflx");
ylabel("cfly");

% Functions definition
function Gnorm = AmpFact_RK2U2(cflx, cfly, kh, dim)
    eikh = exp(-1i*kh);
    if (dim == 1)
        G = 0.5*transpose(cflx)*(-3 + 4*eikh - eikh.^2) ...
        + 0.125*transpose(cflx.^2)*(9 - 24*eikh + 22*eikh.^2 - 8*eikh.^3 + eikh.^4);
    elseif (dim == 2)
        G = 0.5*cflx.*(-3 + 4*eikh - eikh.^2) ...
            + 0.125*(cflx.^2).*(9 - 24*eikh + 22*eikh.^2 - 8*eikh.^3 + eikh.^4) + ...
            0.5*cfly.*(-3 + 4*eikh - eikh.^2) ...
            + 0.125*(cfly.^2).*(9 - 24*eikh + 22*eikh.^2 - 8*eikh.^3 + eikh.^4);
    end
    Gnorm = abs(G);
end
