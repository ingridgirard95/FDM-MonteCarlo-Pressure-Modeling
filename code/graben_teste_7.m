% =========================================================================
% MODELAGEM 2D DA PRESSAO EM UM GRABEN
% METODOS DE MONTE CARLO E DIFERENCAS FINITAS
%
% PROGRAMADORA:
% Ingrid Girard Sanches
%
% CODIGOS-BASE:
% - Paulo Xavier: implementacao principal do metodo de Monte Carlo
% - Fernando Andrade: funcoes do passeio aleatorio
% - Ingrid Girard Sanches: formulacao por Diferencas Finitas
%
% DESCRICAO:	
% Este programa constroi um graben trapezoidal bidimensional e calcula a
% distribuicao de pressao por:
%
% 1) Metodo de Monte Carlo, usando passeio aleatorio com absorcao;
% 2) Metodo de Diferencas Finitas para a equacao de Laplace;
% 3) Metodo de Diferencas Finitas para a equacao de Poisson;
% 4) Composicao do campo final Laplace-Poisson;
% 5) Comparacao quantitativa entre Monte Carlo e Diferencas Finitas.
%
% IMPORTANTE:
% Este arquivo e autocontido. As funcoes auxiliares estao no final do script.
% Requer MATLAB R2016b ou versao posterior para uso de funcoes locais.
% =========================================================================

clear;
clc;
close all;

tic;
rng(42,'twister');

%% =========================================================================
% 1. PARAMETROS DE CONTROLE
% =========================================================================

salvar_figuras = true;
salvar_dados   = true;

% Numero de caminhadas de Monte Carlo por ponto interno
nw = 200;

% Parametros iterativos das Diferencas Finitas
max_iter = 30000;
tol      = 1e-6;

% Peso da contribuicao da solucao de Poisson no campo final
beta = 0.15;

%% =========================================================================
% 2. CRIACAO DA MALHA 2D
% =========================================================================

xi = 0;
xf = 1000;
dx = 10;

zi = 0;
zf = 1000;
dz = 10;

if abs(dx-dz) > eps
    error('Este programa considera dx = dz na equacao de Poisson.');
end

x = xi:dx:xf;
z = zi:dz:zf;

nx = length(x);
nz = length(z);

h = dx;

[X,Z] = meshgrid(x,z);

%% =========================================================================
% 3. GEOMETRIA DO GRABEN
% =========================================================================

% Centro horizontal do graben
x0 = 0.50*xf;

% Semi-largura do topo
a_top = 0.30*xf;

% Semi-largura da base inferior
a_bot = 0.15*xf;

% Espessura maxima do graben
H = 0.25*zf;

% Profundidade do topo do graben
z_top = 0.45*zf;

% Interface superior do graben
interf1 = z_top*ones(1,nx);

% Interface inferior trapezoidal
interf2 = zeros(1,nx);

for i = 1:nx

    distancia = abs(x(i)-x0);

    if distancia <= a_bot

        % Trecho central horizontal
        interf2(i) = z_top + H;

    elseif distancia <= a_top

        % Rampas laterais
        t = (distancia-a_bot)/(a_top-a_bot);
        interf2(i) = z_top + H*(1-t);

    else

        % Fora do graben, topo e base coincidem
        interf2(i) = z_top;

    end

end

%% =========================================================================
% 4. CAMADAS ACIMA DO GRABEN
% =========================================================================

% Espessura entre interf1 e interf3
H3 = 0;

% Espessura entre interf3 e interf4
H4 = 50;

interf3 = max(zi,interf1-H3);
interf4 = max(zi,interf3-H4);

% Margem para evitar coincidencia entre interfaces na malha
z_margin = 0.5*dz;

interf3 = min(interf3,interf1-z_margin);
interf4 = min(interf4,interf3-z_margin);

%% =========================================================================
% 5. INTERPOLACAO DAS INTERFACES SOBRE A MALHA
% =========================================================================

z1_mat = interp1(x,interf1,X,'linear','extrap');
z2_mat = interp1(x,interf2,X,'linear','extrap');
z3_mat = interp1(x,interf3,X,'linear','extrap');
z4_mat = interp1(x,interf4,X,'linear','extrap');

%% =========================================================================
% 6. MASCARAS GEOMETRICAS
% =========================================================================

% Interior estrito do graben
mask_interior = ...
    (Z > z1_mat) & ...
    (Z < z2_mat) & ...
    (abs(X-x0) <= a_top);

% Regiao externa ao graben
mask_exterior = ~mask_interior;

% Identificacao dos pontos internos que possuem os quatro vizinhos internos
vizinhos_internos = ...
    circshift(mask_interior,[ 1  0]) & ...
    circshift(mask_interior,[-1  0]) & ...
    circshift(mask_interior,[ 0  1]) & ...
    circshift(mask_interior,[ 0 -1]);

% Borda discreta interna do graben
mask_borda = mask_interior & ~vizinhos_internos;

% Nucleo interno, usado para a derivada mista
mask_nucleo = mask_interior & vizinhos_internos;

% Indices dos pontos internos
[j_int,i_int] = find(mask_interior);

% Indices dos pontos do nucleo
[j_nucleo,i_nucleo] = find(mask_nucleo);

%% =========================================================================
% 7. PARAMETROS FISICOS
% =========================================================================

g = 9.81;

rho1 = 700;
rho2 = 3000;
rho3 = 5000;
rho4 = 7000;

%% =========================================================================
% 8. CAMPO DE PRESSAO PRESCRITO
% =========================================================================

P_contorno = zeros(nz,nx);

% Regioes estratigraficas externas
mask_sup4 = Z <= z4_mat;

mask_sup3 = ...
    (Z > z4_mat) & ...
    (Z <= z3_mat);

mask_sup1 = ...
    (Z > z3_mat) & ...
    (Z <= z1_mat);

mask_deep = Z >= max(z1_mat,z2_mat);

% Aplicacao de P = rho*g*z
P_contorno(mask_sup4) = g*rho4*Z(mask_sup4);
P_contorno(mask_sup3) = g*rho3*Z(mask_sup3);
P_contorno(mask_sup1) = g*rho1*Z(mask_sup1);
P_contorno(mask_deep) = g*rho2*Z(mask_deep);

% Campo inicial
P_inicial = P_contorno;

% O interior e inicialmente desconhecido
P_inicial(mask_interior) = 0;

%% =========================================================================
% 9. VISUALIZACAO DA MALHA
% =========================================================================

fig1 = figure('Name','Malha regular quadrada');
hold on;

for i = 1:nx
    plot([x(i) x(i)],[z(1) z(end)], ...
        'Color',[0.25 0.25 0.25], ...
        'LineWidth',0.2);
end

for j = 1:nz
    plot([x(1) x(end)],[z(j) z(j)], ...
        'Color',[0.25 0.25 0.25], ...
        'LineWidth',0.2);
end

set(gca,'YDir','reverse');
axis equal;
xlim([xi xf]);
ylim([zi zf]);

title(['Malha regular quadrada: \Delta x = \Delta z = ', ...
    num2str(dx),' m']);

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

hold off;

%% =========================================================================
% 10. VISUALIZACAO DA GEOMETRIA DO GRABEN
% =========================================================================

fig2 = figure('Name','Geometria do graben');
hold on;

for i = 1:nx
    plot([x(i) x(i)],[z(1) z(end)], ...
        'Color',[0.25 0.25 0.25], ...
        'LineWidth',0.2);
end

for j = 1:nz
    plot([x(1) x(end)],[z(j) z(j)], ...
        'Color',[0.25 0.25 0.25], ...
        'LineWidth',0.2);
end

plot(x,interf4,'g-','LineWidth',2);
plot(x,interf3,'m-','LineWidth',2);
plot(x,interf1,'k-','LineWidth',2);
plot(x,interf2,'k-','LineWidth',2);

scatter(X(mask_interior),Z(mask_interior), ...
    10,'r','filled');

set(gca,'YDir','reverse');
axis equal;
xlim([xi xf]);
ylim([zi zf]);

title('Malha e geometria do graben trapezoidal');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

hold off;

%% =========================================================================
% 11. CAMPO INICIAL DE PRESSAO
% =========================================================================

fig3 = figure('Name','Pressao inicial');

imagesc(x,z,P_inicial);
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

colormap jet;

c = colorbar;
c.Label.String = 'Pressao (Pa)';

title('Distribuicao inicial de pressao');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 12. EQUACAO DE LAPLACE POR DF.
% =========================================================================

P_DF = P_contorno;
P_DF(mask_interior) = 0;

erro_DF = inf;

for it_DF = 1:max_iter

    P_old = P_DF;

    for p = 1:numel(j_int)

        j = j_int(p);
        i = i_int(p);

        P_DF(j,i) = 0.25*( ...
            P_old(j+1,i) + ...
            P_old(j-1,i) + ...
            P_old(j,i+1) + ...
            P_old(j,i-1));

    end

    % Reaplicacao das condicoes prescritas
    P_DF(mask_exterior) = P_contorno(mask_exterior);

    erro_DF = max(abs( ...
        P_DF(mask_interior)-P_old(mask_interior)));

    if erro_DF < tol
        break
    end

end

fprintf('\n============================================\n');
fprintf('SOLUCAO DE LAPLACE POR DIFERENCAS FINITAS\n');
fprintf('Iteracoes: %d\n',it_DF);
fprintf('Erro final: %.6e Pa\n',erro_DF);
fprintf('============================================\n');

%% =========================================================================
% 13. SOLUCAO DA EQUACAO DE LAPLACE POR MC.
% =========================================================================

% Vetores auxiliares para o passeio aleatorio
[zdir,xdir] = criar_grid_passeio(nz,nx);

P_MC = P_contorno;
P_MC(mask_interior) = 0;

valores_finais = zeros(nw,1);

fprintf('\nIniciando Monte Carlo...\n');

for p = 1:numel(j_int)

    j0 = j_int(p);
    i0 = i_int(p);

    valores_finais(:) = 0;

    for iw = 1:nw

        j = j0;
        i = i0;

        while true

            passo = realizar_passo([j i],zdir,xdir);

            candidato = [j i] + passo;

            % Protecao contra saida dos limites globais
            if candidato(1) < 1 || ...
               candidato(1) > nz || ...
               candidato(2) < 1 || ...
               candidato(2) > nx

                valores_finais(iw) = P_contorno(j,i);
                break

            end

            % Se o candidato ainda estiver no interior, o passeio continua
            if mask_interior(candidato(1),candidato(2))

                j = candidato(1);
                i = candidato(2);

            else

                % Absorcao na primeira fronteira externa atingida
                valores_finais(iw) = ...
                    P_contorno(candidato(1),candidato(2));

                break

            end

        end

    end

    P_MC(j0,i0) = mean(valores_finais);

end

fprintf('Monte Carlo concluido.\n');
fprintf('Caminhadas por ponto interno: %d\n',nw);

%% =========================================================================
% 14. CALCULO DO TERMO-FONTE DA EQUAÇÃO DE POISSON POR DF.
% =========================================================================

P_fonte = zeros(nz,nx);

for p = 1:numel(j_nucleo)

    j = j_nucleo(p);
    i = i_nucleo(p);

    % Derivada mista d2P/(dx dz)
    P_fonte(j,i) = ( ...
        P_DF(j+1,i+1) - ...
        P_DF(j+1,i-1) - ...
        P_DF(j-1,i+1) + ...
        P_DF(j-1,i-1)) / ...
        (4*dx*dz);

end

%% =========================================================================
% 15. SEGUNDA ETAPA DA SOLUCAO DA EQUACAO DE POISSON POR DF.
% =========================================================================

P_Poisson = zeros(nz,nx);

erro_Poisson = inf;

for it_Poisson = 1:max_iter

    P_old = P_Poisson;

    for p = 1:numel(j_int)

        j = j_int(p);
        i = i_int(p);

        P_Poisson(j,i) = 0.25*( ...
            P_old(j+1,i) + ...
            P_old(j-1,i) + ...
            P_old(j,i+1) + ...
            P_old(j,i-1) - ...
            h^2*P_fonte(j,i));

    end

    % Condicao homogenea fora do corpo
    P_Poisson(mask_exterior) = 0;

    erro_Poisson = max(abs( ...
        P_Poisson(mask_interior)- ...
        P_old(mask_interior)));

    if erro_Poisson < tol
        break
    end

end

fprintf('\n============================================\n');
fprintf('SOLUCAO DE POISSON POR DIFERENCAS FINITAS\n');
fprintf('Iteracoes: %d\n',it_Poisson);
fprintf('Erro final: %.6e\n',erro_Poisson);
fprintf('============================================\n');

%% =========================================================================
% 16. CAMPO FINAL LAPLACE-POISSON
% =========================================================================

P_final = P_contorno;

P_final(mask_interior) = ...
    P_DF(mask_interior) + ...
    beta*P_Poisson(mask_interior);

% Nao recortar negativos: o corte altera a equacao discreta.

%% 16A. CORRECAO POISSON POR MONTE CARLO (MESMA FONTE DO DF)
% Para Delta Q=f, Q=E[-h^2/4 * soma_{k=0}^{tau-1} f(S_k)].
% Contorno de Q=0. Os mesmos nos e contornos de Laplace sao usados.
% Nao utilizar P_MC_Laplace como campo final.
P_MC_Laplace = P_MC;
P_MC_Poisson = zeros(nz,nx);
P_MC_final = P_contorno;
EP_MC_final = zeros(nz,nx);
P_DF_final = P_contorno;
P_DF_final(mask_interior) = P_DF(mask_interior) + beta*P_Poisson(mask_interior);
max_passos_MC = 100000;
for p=1:numel(j_int)
    j0=j_int(p); i0=i_int(p);
    amostras=zeros(nw,1);
    for iw=1:nw
        j=j0; i=i0; soma=0; n_passos=0;
        while mask_interior(j,i)
            n_passos=n_passos+1;
            if n_passos>max_passos_MC
                error('Passeio MC excedeu max_passos_MC; nao truncar.');
            end
            soma=soma-(h^2/4)*P_fonte(j,i);
            passo=realizar_passo([j i],zdir,xdir);
            j=j+passo(1); i=i+passo(2);
        end
        amostras(iw)=P_contorno(j,i)+beta*soma;
    end
    P_MC_final(j0,i0)=mean(amostras);
    EP_MC_final(j0,i0)=std(amostras,0)/sqrt(nw);
end
% Recalcula tambem a correcao MC usando a mesma realizacao final em media:
% Como os passeios finais sao independentes dos usados para Laplace,
% P_MC_final nao deve ser decomposto usando P_MC_Laplace desta execucao.
% Para comparacao final, utilizar diretamente P_MC_final.
% Sem truncamento: nao recortar pressoes negativas artificialmente.
P_final=P_DF_final;
% Auditoria do residuo discreto DF no interior
ids=sub2ind([nz nx],j_int,i_int);
residuo_final=zeros(numel(ids),1);
for p=1:numel(ids)
    j=j_int(p); i=i_int(p);
    residuo_final(p)=P_DF_final(j+1,i)+P_DF_final(j-1,i)+ ...
        P_DF_final(j,i+1)+P_DF_final(j,i-1)-4*P_DF_final(j,i) ...
        -beta*h^2*P_fonte(j,i);
end
fprintf('Defeito maximo stencil campo final DF: %.6e Pa\n',max(abs(residuo_final)));

%% =========================================================================
% 17. COMPARACAO ENTRE MONTE CARLO E DIFERENCAS FINITAS
% =========================================================================

diferenca = zeros(nz,nx);

diferenca(mask_interior) = ...
    P_MC_final(mask_interior) - ...
    P_DF_final(mask_interior);

erro_abs_max = max(abs(diferenca(mask_interior)));

rmse = sqrt(mean( ...
    diferenca(mask_interior).^2));

denominador = max(abs(P_DF_final(mask_interior)),eps);

erro_relativo_medio = 100*mean( ...
    abs(diferenca(mask_interior))./denominador);

coef_correlacao = corrcoef( ...
    P_MC_final(mask_interior), ...
    P_DF_final(mask_interior));

if numel(coef_correlacao) >= 4
    R = coef_correlacao(1,2);
else
    R = NaN;
end

fprintf('\n============================================\n');
fprintf('COMPARACAO MONTE CARLO x DIFERENCAS FINITAS\n');
fprintf('Erro absoluto maximo: %.6e Pa\n',erro_abs_max);
fprintf('RMSE: %.6e Pa\n',rmse);
fprintf('Erro relativo medio: %.6f %%\n',erro_relativo_medio);
fprintf('Coeficiente de correlacao: %.6f\n',R);
fprintf('============================================\n');

%% =========================================================================
% 18. FIGURA DA SOLUCAO POR MONTE CARLO
% =========================================================================

fig4 = figure('Name','Monte Carlo');

imagesc(x,z,P_MC_final);
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

colormap jet;

c = colorbar;
c.Label.String = 'Pressao (Pa)';

title(['Campo FINAL de pressao por Monte Carlo: ', ...
    num2str(nw),' caminhadas/ponto']);

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 19. FIGURA DA SOLUCAO DE LAPLACE POR DIFERENCAS FINITAS
% =========================================================================

fig5 = figure('Name','DF Laplace');

imagesc(x,z,P_DF);
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

colormap jet;

c = colorbar;
c.Label.String = 'Pressao (Pa)';

title('Distribuicao de pressao por Diferencas Finitas (Laplace)');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 20. FIGURA DO TERMO-FONTE
% =========================================================================

fig6 = figure('Name','Termo-fonte');

imagesc(x,z,P_fonte);
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

colormap jet;

c = colorbar;
c.Label.String = 'Termo-fonte';

title('Termo-fonte obtido pela derivada mista');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 21. FIGURA DA SOLUCAO DE POISSON
% =========================================================================

fig7 = figure('Name','DF Poisson');

imagesc(x,z,P_Poisson);
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

colormap jet;

c = colorbar;
c.Label.String = 'Correcao de pressao';

title('Solucao da equacao de Poisson');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 22. FIGURA DO CAMPO FINAL
% =========================================================================

fig8 = figure('Name','Campo final');

imagesc(x,z,P_final);
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

colormap jet;

c = colorbar;
c.Label.String = 'Pressao (Pa)';

title('Campo final de pressao no graben');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 23. FIGURA DA DIFERENCA ENTRE OS METODOS
% =========================================================================

fig9 = figure('Name','Diferenca MC - DF');

diferenca_fig=diferenca; diferenca_fig(~mask_interior)=NaN;
imagesc(x,z,diferenca_fig,'AlphaData',isfinite(diferenca_fig));
set(gca,'YDir','reverse');

axis equal;
xlim([xi xf]);
ylim([zi zf]);

amplitude=max(abs(diferenca(mask_interior)));
if amplitude==0, amplitude=1e-6; end
rampa=linspace(0,1,128)';
colormap([rampa rampa ones(128,1); ones(128,1) flipud(rampa) flipud(rampa)]);
caxis([-amplitude amplitude]);
c = colorbar;
c.Label.String = 'MC - DF (Pa)';

title('Campo final: diferenca MC - DF');

xlabel('Distancia (m)');
ylabel('Profundidade (m)');

%% =========================================================================
% 24. GRAFICO DE DISPERSAO MC x DF
% =========================================================================

fig10 = figure('Name','Comparacao MC x DF');

scatter( ...
    P_DF_final(mask_interior), ...
    P_MC_final(mask_interior), ...
    18,'filled');

hold on;

valor_min = min([ ...
    P_DF_final(mask_interior); ...
    P_MC_final(mask_interior)]);

valor_max = max([ ...
    P_DF_final(mask_interior); ...
    P_MC_final(mask_interior)]);

plot([valor_min valor_max], ...
     [valor_min valor_max], ...
     'k--','LineWidth',1.5);

hold off;

axis equal;
grid on;

xlabel('Pressao FINAL por Diferencas Finitas (Pa)');
ylabel('Pressao FINAL por Monte Carlo (Pa)');

title(['Comparacao MC x DF: R = ',num2str(R,'%.4f')]);

%% =========================================================================
% 25. SALVAMENTO DAS FIGURAS
% =========================================================================

if salvar_figuras

    exportar_figura(fig1,'01_malha_regular');
    exportar_figura(fig2,'02_geometria_graben');
    exportar_figura(fig3,'03_pressao_inicial');
    exportar_figura(fig4,'04_pressao_monte_carlo');
    exportar_figura(fig5,'05_pressao_diferencas_finitas');
    exportar_figura(fig6,'06_termo_fonte');
    exportar_figura(fig7,'07_solucao_poisson');
    exportar_figura(fig8,'08_campo_final');
    exportar_figura(fig9,'09_diferenca_MC_DF');
    exportar_figura(fig10,'10_correlacao_MC_DF');

end

%% =========================================================================
% 26. SALVAMENTO DOS DADOS
% =========================================================================

if salvar_dados

    save('resultados_modelagem_graben.mat', ...
        'x','z','X','Z', ...
        'interf1','interf2','interf3','interf4', ...
        'mask_interior','mask_borda','mask_nucleo', ...
        'P_contorno','P_inicial','P_DF','P_MC', ...
        'P_fonte','P_Poisson','P_final','diferenca', ...
        'P_MC_Laplace','P_MC_final','P_DF_final','EP_MC_final','residuo_final', ...
        'rho1','rho2','rho3','rho4','g', ...
        'nw','beta','tol','max_iter', ...
        'erro_DF','erro_Poisson', ...
        'erro_abs_max','rmse', ...
        'erro_relativo_medio','R');

end

%% =========================================================================
% 27. TEMPO TOTAL DE EXECUCAO
% =========================================================================

tempo_total = toc;

fprintf('\nTempo total de execucao: %.2f segundos\n',tempo_total);

%% =========================================================================
% FUNCOES LOCAIS
% =========================================================================

function [zvec,xvec] = criar_grid_passeio(nz,nx)
% =========================================================================
% Cria os vetores de deslocamento usados pelo passeio aleatorio.
%
% Convencao:
% -1 representa reducao do indice;
% +1 representa aumento do indice.
% =========================================================================

zvec = zeros(nz,2);
xvec = zeros(nx,2);

% Eixo vertical
zvec(:,1) = -1;
zvec(:,2) =  1;

% Borda superior
zvec(1,:) = [1 1];

% Borda inferior
zvec(end,:) = [-1 -1];

% Eixo horizontal
xvec(:,1) = -1;
xvec(:,2) =  1;

% Borda esquerda
xvec(1,:) = [1 1];

% Borda direita
xvec(end,:) = [-1 -1];

end

function passo = realizar_passo(posicao,zdir,xdir)
% =========================================================================
% Sorteia um passo entre quatro possibilidades:
%
% 1) Cima;
% 2) Direita;
% 3) Baixo;
% 4) Esquerda.
% =========================================================================

indice = randi([1 4],1,1);

linha  = posicao(1);
coluna = posicao(2);

switch indice

    case 1

        % Cima: reduz o indice da linha
        passo = [zdir(linha,1),0];

    case 2

        % Direita: aumenta o indice da coluna
        passo = [0,xdir(coluna,2)];

    case 3

        % Baixo: aumenta o indice da linha
        passo = [zdir(linha,2),0];

    otherwise

        % Esquerda: reduz o indice da coluna
        passo = [0,xdir(coluna,1)];

end

end

function exportar_figura(fig,nome_arquivo)
% =========================================================================
% Exporta uma figura em PDF e PNG.
% =========================================================================

set(fig,'Color','w');
set(fig,'PaperPositionMode','auto');

print(fig,[nome_arquivo,'.pdf'], ...
    '-dpdf','-r300','-bestfit');

print(fig,[nome_arquivo,'.png'], ...
    '-dpng','-r300');

end