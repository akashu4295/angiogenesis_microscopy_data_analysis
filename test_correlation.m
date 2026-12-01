load('angiogenesis_growth_flux_lagrangian_strain.mat');

A = Growth;
B = E2;

%% Pearson and Spearman
mask = ~isnan(A) & ~isnan(B);
r_pearson = corr(A(mask), B(mask), 'Type', 'Pearson');
r_spearman = corr(A(mask), B(mask), 'Type', 'Spearman');
disp("Pearson: "+ num2str(r_pearson))
disp("Spearman: "+ num2str(r_spearman))

%% Gradient correlation
[Ax, Ay] = gradient(A);
[Bx, By] = gradient(B);
dotp = Ax.*Bx + Ay.*By;
magA = hypot(Ax,Ay);
magB = hypot(Bx,By);
grad_corr = mean(dotp(mask)./(magA(mask).*magB(mask) + eps));
disp("Gradient correlation: "+ num2str(grad_corr))