% =========================================================================
% MODELAGEM 2D DA PRESSAO EM UM HORST
% METODOS DE MONTE CARLO E DIFERENCAS FINITAS
% PROGRAMADORA: Ingrid Girard 
%
% Ingrid Girard: formulacao por Diferencas Finitas
%
% DESCRICAO:	
% Este programa constroi um horst trapezoidal bidimensional e calcula a
% Distribuição de pressao por:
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
clear; clc; close all; tic; rng(42,'twister');
%% =========================================================================
% 1. PARAMETROS DE CONTROLE
% =========================================================================
salvar_figuras = true; salvar_dados = true;
% Numero de caminhadas de Monte Carlo por ponto interno
nw = 200;
% Parametros iterativos das Diferencas Finitas
max_iter = 30000; tol = 1e-6;
% Peso da contribuicao da solucao de Poisson no campo final
beta = 0.15;
%% =========================================================================
% 2. CRIACAO DA MALHA 2D
% =========================================================================
xi = 0; xf = 1000; dx = 10;
zi = 0; zf = 1000; dz = 10;

if abs(dx-dz) > eps
    error('Este programa considera dx = dz na equacao de Poisson.');
end

x = xi:dx:xf; z = zi:dz:zf;
nx = length(x); nz = length(z); h = dx; [X,Z] = meshgrid(x,z);
%% =========================================================================
% 3. GEOMETRIA DO HORST
% =========================================================================
% O horst e representado como um bloco central elevado. Para manter a mesma
% logica usada no graben, o corpo continua sendo definido entre duas
% interfaces: interf1 (superior) e interf2 (inferior). A diferenca e que,
% no horst, a interface superior sobe na regiao central, enquanto a interface
% inferior permanece horizontal.
% Centro horizontal do horst
x0 = 0.50*xf;
% Semi-largura da parte central horizontal elevada
a_bot = 0.15*xf;
% Semi-largura total do horst, incluindo as rampas laterais
a_top = 0.30*xf;
% Altura maxima do soerguimento
H = 0.25*zf;
% Profundidade da base horizontal do horst
z_base = 0.70*zf;
% Interface inferior horizontal
interf2 = z_base*ones(1,nx);
% Interface superior trapezoidal
interf1 = zeros(1,nx);

for i = 1:nx

    distancia = abs(x(i)-x0);

    if distancia <= a_bot

        % Trecho central horizontal elevado
        interf1(i) = z_base - H;

    elseif distancia <= a_top

        % Rampas laterais do horst
        t = (distancia-a_bot)/(a_top-a_bot);
        interf1(i) = (z_base-H) + H*t;

    else

        % Fora do horst, topo e base coincidem
        interf1(i) = z_base;

    end

end

%% =========================================================================
% 4. CAMADAS ACIMA DO HORST
% =========================================================================
% Espessura entre interf1 e interf3
H3 = 0;
% Espessura entre interf3 e interf4
H4 = 50;
% As camadas superiores acompanham a geometria elevada do topo do horst.
interf3 = max(zi,interf1-H3); interf4 = max(zi,interf3-H4);
% Margem para evitar coincidencia entre interfaces na malha
z_margin = 0.5*dz; interf3 = min(interf3,interf1-z_margin); interf4 = min(interf4,interf3-z_margin);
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
% Interior estrito do horst
mask_interior =(Z > z1_mat) & (Z < z2_mat) & (abs(X-x0) <= a_top);
% Regiao externa ao horst
mask_exterior = ~mask_interior;
% Identificacao dos pontos internos que possuem os quatro vizinhos internos
vizinhos_internos = circshift(mask_interior,[ 1  0]) & circshift(mask_interior,[-1  0]) & circshift(mask_interior,[ 0  1]) & circshift(mask_interior,[ 0 -1]);
% Borda discreta interna do horst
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
g = 9.81; rho1 = 700; rho2 = 3000; rho3 = 5000; rho4 = 7000;
%% =========================================================================
% 8. CAMPO DE PRESSAO PRESCRITO
% =========================================================================
P_contorno = zeros(nz,nx);
% Regioes estratigraficas externas
mask_sup4 = Z <= z4_mat; mask_sup3 = (Z > z4_mat) & (Z <= z3_mat);
mask_sup1 =(Z > z3_mat) & (Z <= z1_mat); mask_deep = Z >= max(z1_mat,z2_mat);
% Aplicacao de P = rho*g*z
P_contorno(mask_sup4) = g*rho4*Z(mask_sup4); P_contorno(mask_sup3) = g*rho3*Z(mask_sup3); P_contorno(mask_sup1) = g*rho1*Z(mask_sup1); P_contorno(mask_deep) = g*rho2*Z(mask_deep);
% Campo inicial
P_inicial = P_contorno;
% O interior e inicialmente desconhecido
P_inicial(mask_interior) = 0;
%% =========================================================================
% 9. VISUALIZACAO DA MALHA
% =========================================================================
fig1 = figure('Name','Malha quadrada regular'); hold on;

for i = 1:nx
    plot([x(i) x(i)],[z(1) z(end)],... 
        'Color',[0.25 0.25 0.25], ...
        'LineWidth',0.2);
end

for j = 1:nz
    plot([x(1) x(end)],[z(j) z(j)], ...
        'Color',[0.25 0.25 0.25], ...
        'LineWidth',0.2);
end

set(gca,'YDir','reverse'); axis equal; xlim([xi xf]); ylim([zi zf]);
title(['Malha quadrada regular: \Delta x = \Delta z = ',num2str(dx),' m']);
xlabel('Distância (m)'); ylabel('Profundidade (m)'); hold off;
%% =========================================================================
% 10. VISUALIZACAO DA GEOMETRIA DO HORST
% =========================================================================
fig2 = figure('Name','Geometria do horst');
hold on;
for i = 1:nx
plot([x(i) x(i)],[z(1) z(end)],'Color',[0.25 0.25 0.25],'LineWidth',0.2);
end
for j = 1:nz
plot([x(1) x(end)],[z(j) z(j)],'Color',[0.25 0.25 0.25],'LineWidth',0.2);
end
plot(x,interf4,'g-','LineWidth',2);
plot(x,interf3,'m-','LineWidth',2);
plot(x,interf1,'k-','LineWidth',2);
plot(x,interf2,'k-','LineWidth',2);
scatter(X(mask_interior),Z(mask_interior), 10,'r','filled');
set(gca,'YDir','reverse'); axis equal;
xlim([xi xf]); ylim([zi zf]);
title('Malha e geometria do Horst');
xlabel('Distância (m)');
ylabel('Profundidade (m)');
hold off;
%% =========================================================================
% 11. CAMPO INICIAL DE PRESSAO
% =========================================================================
fig3 = figure('Name','Pressão inicial');
imagesc(x,z,P_inicial); set(gca,'YDir','reverse'); axis equal;
xlim([xi xf]); ylim([zi zf]); colormap jet;
c = colorbar; c.Label.String = 'Pressão (Pa)';
title('Distribuição inicial DF');
xlabel('Distância (m)');
ylabel('Profundidade (m)');
%% =========================================================================
% 12. PRIMEIRA ETAPA: EQUACAO DE LAPLACE POR DF
% =========================================================================
P_DF = P_contorno; % condicoes de contorno. 
P_DF(mask_interior) = 0; erro_DF = inf;
for it_DF = 1:max_iter
    P_old = P_DF;
    for p = 1:numel(j_int)
        j = j_int(p);
        i = i_int(p);
P_DF(j,i)=0.25*(P_old(j+1,i)+P_old(j-1,i)+P_old(j,i+1)+P_old(j,i-1));
    end
    % Reaplicacao das condicoes prescritas
    P_DF(mask_exterior) = P_contorno(mask_exterior);
    erro_DF = max(abs(P_DF(mask_interior)-P_old(mask_interior)));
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
% 13. PRIMEIRA ETAPA: EQUACAO DE LAPLACE POR MONTE CARLO
% =========================================================================
% O passeio aleatorio estima a solucao harmonica com as mesmas condicoes
% de contorno usadas na solucao de Laplace por Diferencas Finitas.
[zdir,xdir] = criar_grid_passeio(nz,nx);
P_MC_Laplace = P_contorno;
P_MC_Laplace(mask_interior) = 0;
valores_finais = zeros(nw,1);
max_passos = 100000;
fprintf('\nIniciando Monte Carlo para Laplace...\n');
for p = 1:numel(j_int)
    j0 = j_int(p); i0 = i_int(p);
    valores_finais(:) = 0;
    for iw = 1:nw
        j = j0; i = i0; passos = 0;
        while passos < max_passos
            passos = passos + 1;
            passo = realizar_passo([j i],zdir,xdir);
            candidato = [j i] + passo;
            if candidato(1)<1 || candidato(1)>nz || candidato(2)<1 || candidato(2)>nx
                valores_finais(iw)=P_contorno(j,i); break
            end
            if mask_interior(candidato(1),candidato(2))
                j=candidato(1); i=candidato(2);
            else
                valores_finais(iw)=P_contorno(candidato(1),candidato(2)); break
            end
        end
        if passos >= max_passos
            valores_finais(iw)=P_contorno(j,i);
        end
    end
    P_MC_Laplace(j0,i0)=mean(valores_finais);
end
fprintf('Monte Carlo de Laplace concluido: %d passeios/ponto.\n',nw);

%% =========================================================================
% 14. TERMO-FONTE PARA O PROBLEMA DE POISSON
% =========================================================================
% A mesma definicao discreta do termo-fonte e aplicada separadamente aos
% campos harmonicos obtidos por DF e MC, mantendo a comparacao equivalente.
P_fonte_DF = zeros(nz,nx);
P_fonte_MC = zeros(nz,nx);
for p = 1:numel(j_nucleo)
    j=j_nucleo(p); i=i_nucleo(p);
    P_fonte_DF(j,i)=(P_DF(j+1,i+1)-P_DF(j+1,i-1)-P_DF(j-1,i+1)+P_DF(j-1,i-1))/(4*dx*dz);
    P_fonte_MC(j,i)=(P_MC_Laplace(j+1,i+1)-P_MC_Laplace(j+1,i-1)-P_MC_Laplace(j-1,i+1)+P_MC_Laplace(j-1,i-1))/(4*dx*dz);
end
% Mantem o nome historico para compatibilidade com rotinas/arquivos antigos.
P_fonte = P_fonte_DF;

%% =========================================================================
% 15. SEGUNDA ETAPA: PROBLEMA DE POISSON POR DIFERENCAS FINITAS
% =========================================================================
P_Poisson_DF = zeros(nz,nx); erro_Poisson = inf;
for it_Poisson=1:max_iter
    P_old=P_Poisson_DF;
    for p=1:numel(j_int)
        j=j_int(p); i=i_int(p);
        P_Poisson_DF(j,i)=0.25*(P_old(j+1,i)+P_old(j-1,i)+P_old(j,i+1)+P_old(j,i-1)-h^2*P_fonte_DF(j,i));
    end
    P_Poisson_DF(mask_exterior)=0;
    erro_Poisson=max(abs(P_Poisson_DF(mask_interior)-P_old(mask_interior)));
    if erro_Poisson<tol, break; end
end
P_Poisson=P_Poisson_DF;
fprintf('\nPoisson DF: %d iteracoes; erro final = %.6e\n',it_Poisson,erro_Poisson);

%% =========================================================================
% 16. SEGUNDA ETAPA: PROBLEMA DE POISSON POR MONTE CARLO
% =========================================================================
% Representacao discreta: u(x)=E[g(X_tau)] + E[sum (h^2/4) f(X_k)].
% Como a correcao de Poisson tem contorno homogeneo, g=0.
P_Poisson_MC=zeros(nz,nx);
acum_fonte=zeros(nw,1);
fprintf('Iniciando Monte Carlo para Poisson...\n');
for p=1:numel(j_int)
    j0=j_int(p); i0=i_int(p); acum_fonte(:)=0;
    for iw=1:nw
        j=j0; i=i0; soma_f=0; passos=0;
        while passos<max_passos
            passos=passos+1;
            soma_f = soma_f - (h^2/4)*P_fonte_MC(j,i);
            passo=realizar_passo([j i],zdir,xdir);
            candidato=[j i]+passo;
            if candidato(1)<1 || candidato(1)>nz || candidato(2)<1 || candidato(2)>nx
                break
            end
            if mask_interior(candidato(1),candidato(2))
                j=candidato(1); i=candidato(2);
            else
                break
            end
        end
        acum_fonte(iw)=soma_f;
    end
    P_Poisson_MC(j0,i0)=mean(acum_fonte);
end
fprintf('Monte Carlo de Poisson concluido.\n');

%% =========================================================================
% 17. COMPOSICAO DOS CAMPOS FINAIS E COMPARACAO MC x DF
% =========================================================================
P_DF_final=P_contorno;
P_MC_final=P_contorno;
P_DF_final(mask_interior)=P_DF(mask_interior)+beta*P_Poisson_DF(mask_interior);
P_MC_final(mask_interior)=P_MC_Laplace(mask_interior)+beta*P_Poisson_MC(mask_interior);
P_DF_final(P_DF_final<0)=0; P_MC_final(P_MC_final<0)=0;
% aliases para manter compatibilidade
P_final=P_DF_final; P_MC=P_MC_final;

diferenca=zeros(nz,nx);
diferenca(mask_interior)=P_MC_final(mask_interior)-P_DF_final(mask_interior);
MC=P_MC_final(mask_interior); DF=P_DF_final(mask_interior);
validos=isfinite(MC)&isfinite(DF); MC=MC(validos); DF=DF(validos);
erro_abs_max=max(abs(MC-DF));
mae=mean(abs(MC-DF));
rmse=sqrt(mean((MC-DF).^2));
denominador=max(abs(DF),eps);
erro_relativo_medio=100*mean(abs(MC-DF)./denominador);
erro_relativo_global=100*norm(MC-DF)/max(norm(DF),eps);
matriz_correlacao=corrcoef(MC,DF);
if isequal(size(matriz_correlacao),[2 2]), R=matriz_correlacao(1,2); else, R=NaN; end
fprintf('\n============================================\n');
fprintf('COMPARACAO DOS CAMPOS FINAIS MC x DF - HORST\n');
fprintf('Pontos comparados: %d\n',numel(MC));
fprintf('MAE: %.6e Pa\n',mae);
fprintf('RMSE: %.6e Pa\n',rmse);
fprintf('Erro absoluto maximo: %.6e Pa\n',erro_abs_max);
fprintf('Erro relativo medio: %.6f %%\n',erro_relativo_medio);
fprintf('Erro relativo global: %.6f %%\n',erro_relativo_global);
fprintf('Coeficiente de correlacao R: %.6f\n',R);
fprintf('============================================\n');

% Grafico de dispersao dos campos finais
DF_MPa=DF/1e6; MC_MPa=MC/1e6;
fig10=figure('Name','Comparacao final MC x DF');
scatter(DF_MPa,MC_MPa,12,'filled'); hold on;
lim_min=min([DF_MPa;MC_MPa]); lim_max=max([DF_MPa;MC_MPa]);
if lim_max==lim_min, margem=1; else, margem=0.03*(lim_max-lim_min); end
plot([lim_min-margem lim_max+margem],[lim_min-margem lim_max+margem],'k--','LineWidth',1.5);
xlim([lim_min-margem lim_max+margem]); ylim([lim_min-margem lim_max+margem]); axis square; grid on; box on;
xlabel('Pressao final por DF (MPa)'); ylabel('Pressao final por MC (MPa)');
title(sprintf('Horst: correlacao MC x DF, R = %.4f',R)); hold off;

%% =========================================================================
% 18. FIGURA DA SOLUCAO POR MONTE CARLO
% =========================================================================
fig4 = figure('Name','Campo final Monte Carlo'); imagesc(x,z,P_MC_final); set(gca,'YDir','reverse');
axis equal; xlim([xi xf]); ylim([zi zf]);
colormap jet; c = colorbar;
c.Label.String = 'Pressão (Pa)'; title(['Campo final por Monte Carlo: ', num2str(nw),' passeios/ponto']);
xlabel('Distância (m)'); ylabel('Profundidade (m)');
%% =========================================================================
% 19. FIGURA DA SOLUCAO DE LAPLACE POR DIFERENCAS FINITAS
% =========================================================================
fig5 = figure('Name','Campo final DF'); imagesc(x,z,P_DF_final); set(gca,'YDir','reverse'); axis equal; 
xlim([xi xf]); ylim([zi zf]); colormap jet; c = colorbar; c.Label.String = 'Pressão (Pa)';
title('Campo final por Diferenças Finitas'); xlabel('Distância (m)'); ylabel('Profundidade (m)');
%% =========================================================================
% 20. FIGURA DO TERMO-FONTE
% =========================================================================
fig6 = figure('Name','Termo-fonte'); imagesc(x,z,P_fonte_DF); set(gca,'YDir','reverse');
axis equal; xlim([xi xf]); ylim([zi zf]); colormap jet; c = colorbar; c.Label.String = 'Termo-fonte';
title('Termo-fonte de Poisson: derivada mista DF'); xlabel('Distância (m)'); ylabel('Profundidade (m)');
%% =========================================================================
% 21. FIGURA DA CORRECAO DE POISSON
% =========================================================================
fig7 = figure('Name','Correcao de Poisson DF'); imagesc(x,z,P_Poisson_DF); set(gca,'YDir','reverse');
axis equal; xlim([xi xf]); ylim([zi zf]); colormap jet; c = colorbar; c.Label.String = 'Correcao de pressao (Pa)';
title('Correcao de Poisson no interior do horst'); xlabel('Distancia (m)'); ylabel('Profundidade (m)'); hold on;
plot(x,interf1,'k-','LineWidth',1.5); plot(x,interf2,'k-','LineWidth',1.5); hold off;
%% =========================================================================
% 22. FIGURA DO CAMPO FINAL LAPLACE-POISSON
% =========================================================================
fig8 = figure('Name','Campo final Laplace-Poisson DF'); imagesc(x,z,P_DF_final); set(gca,'YDir','reverse'); axis equal;
xlim([xi xf]); ylim([zi zf]); colormap jet; c = colorbar; c.Label.String = 'Pressao (Pa)';
title('Campo final de pressao no horst: Laplace-Poisson'); xlabel('Distancia (m)'); ylabel('Profundidade (m)'); hold on;
plot(x,interf1,'k-','LineWidth',1.5); plot(x,interf2,'k-','LineWidth',1.5); hold off;
%% =========================================================================
% 23. FIGURA DA DIFERENCA ENTRE OS METODOS
% =========================================================================
fig9 = figure('Name','Diferenca MC - DF');
imagesc(x,z,diferenca); set(gca,'YDir','reverse');
axis equal; xlim([xi xf]); ylim([zi zf]);
colormap jet; c = colorbar; c.Label.String = 'Diferença de pressão (Pa)';
title('Diferença entre MC e DF'); xlabel('Distância (m)'); ylabel('Profundidade (m)');
%% =========================================================================
% 24. GRAFICO DE DISPERSAO MC x DF
% =========================================================================
% A figura fig10 foi criada na Secao 17 usando os CAMPOS FINAIS equivalentes.
%% =========================================================================
% CONTORNO DO HORST E ESCALAS COMPARTILHADAS (APENAS VISUAL)
% A isolinha 0.5 da mascara binaria acompanha o trapezio discreto.
% Nao modifica nenhum campo numerico ou resultado da comparacao.
% =========================================================================
figuras_com_contorno = [fig3 fig4 fig5 fig6 fig7 fig8 fig9];
for k_borda = 1:numel(figuras_com_contorno)
    figura_borda = figuras_com_contorno(k_borda);
    ax_borda = findobj(figura_borda,'Type','axes');
    ax_borda = ax_borda(1);
    hold(ax_borda,'on');
    contour(ax_borda,x,z,double(mask_interior),[0.5 0.5], ...
        'LineColor','k','LineWidth',2.0,'HandleVisibility','off');
    hold(ax_borda,'off');
end
% Mesma escala cromatica para os campos finais DF e MC.
limites_pressao = [min([P_DF_final(:);P_MC_final(:)]), ...
                   max([P_DF_final(:);P_MC_final(:)])];
if limites_pressao(1) == limites_pressao(2)
    limites_pressao = limites_pressao + [-1 1];
end
for figura_escala = [fig4 fig5 fig8]
    ax_escala = findobj(figura_escala,'Type','axes');
    caxis(ax_escala(1),limites_pressao);
    colormap(figura_escala,jet(256));
end
% Escala simetrica para a diferenca MC - DF, com zero no centro.
ax_diferenca = findobj(fig9,'Type','axes');
limite_diferenca = max(abs(diferenca(mask_interior)));
if ~isfinite(limite_diferenca) || limite_diferenca == 0
    limite_diferenca = 1;
end
caxis(ax_diferenca(1),[-limite_diferenca limite_diferenca]);
n_cor = 128;
mapa_divergente = [linspace(0,1,n_cor)' linspace(0,1,n_cor)' ones(n_cor,1); ...
                   ones(n_cor,1) linspace(1,0,n_cor)' linspace(1,0,n_cor)'];
colormap(fig9,mapa_divergente);
clear figuras_com_contorno k_borda figura_borda ax_borda limites_pressao ...
      figura_escala ax_escala ax_diferenca limite_diferenca n_cor mapa_divergente;

%% =========================================================================
% PADRONIZACAO EXCLUSIVAMENTE VISUAL DAS FIGURAS
% Nao altera matrizes, metodos, parametros, metricas ou resultados.
% =========================================================================
figuras_padronizar = [fig1 fig2 fig3 fig4 fig5 fig6 fig7 fig8 fig9 fig10];
for k_fig = 1:numel(figuras_padronizar)
    f_vis = figuras_padronizar(k_fig);
    set(f_vis,'Color','w','Units','pixels','Position',[100 100 1100 800]);
    set(f_vis,'PaperPositionMode','auto');
    eixos_vis = findall(f_vis,'Type','axes');
    for k_ax = 1:numel(eixos_vis)
        ax_vis = eixos_vis(k_ax);
        set(ax_vis,'FontName','Times New Roman','FontSize',14, ...
            'FontWeight','bold','LineWidth',1.2,'Box','on');
        tit_vis = get(ax_vis,'Title');
        set(tit_vis,'FontName','Times New Roman','FontSize',18,'FontWeight','bold');
        labx_vis = get(ax_vis,'XLabel');
        laby_vis = get(ax_vis,'YLabel');
        set(labx_vis,'FontName','Times New Roman','FontSize',16,'FontWeight','bold');
        set(laby_vis,'FontName','Times New Roman','FontSize',16,'FontWeight','bold');
    end
    barras_vis = findall(f_vis,'Type','ColorBar');
    for k_cb = 1:numel(barras_vis)
        cb_vis = barras_vis(k_cb);
        set(cb_vis,'FontName','Times New Roman','FontSize',14,'FontWeight','bold');
        set(get(cb_vis,'Label'),'FontName','Times New Roman', ...
            'FontSize',16,'FontWeight','bold');
    end
end
clear k_fig f_vis eixos_vis k_ax ax_vis tit_vis labx_vis laby_vis ...
      barras_vis k_cb cb_vis figuras_padronizar;

%% =========================================================================
% PAINEL TRIPLO: OS MESMOS CAMPOS DAS FIGURAS INDIVIDUAIS
% (a) DF | (b) MC | (c) MC - DF
% Somente visualizacao. Nao altera os resultados numericos.
% =========================================================================
fig11 = figure('Name','HORST - TRES RESULTADOS FINAIS', ...
    'Color','w','Units','pixels','Position',[40 80 2100 690], ...
    'Visible','on');

campos_painel = {P_DF_final, P_MC_final, diferenca};
titulos_painel = {'(a) Finite-difference solution', ...
                  '(b) Monte Carlo solution', ...
                  '(c) MC - FDM difference'};
limites_painel = [min([P_DF_final(:);P_MC_final(:)]), ...
                  max([P_DF_final(:);P_MC_final(:)])];
if limites_painel(1) >= limites_painel(2)
    limites_painel = limites_painel(1)+[-1 1];
end
limite_residuo = max(abs(diferenca(mask_interior)));
if isempty(limite_residuo) || ~isfinite(limite_residuo) || limite_residuo == 0
    limite_residuo = 1;
end

% Posicoes explicitas para manter tres mapas do mesmo tamanho e sem sobreposicao.
posicoes_painel = [0.060 0.16 0.225 0.72; ...
                   0.390 0.16 0.225 0.72; ...
                   0.720 0.16 0.225 0.72];
for k_painel = 1:3
    ax_painel = axes('Parent',fig11, ...
        'Position',posicoes_painel(k_painel,:));
    if k_painel == 3
        % Branco fora do Horst: somente a diferenca no interior.
        dados_painel = diferenca;
        dados_painel(~mask_interior) = NaN;
    else
        dados_painel = campos_painel{k_painel};
    end
    h_im = imagesc(ax_painel,x,z,dados_painel);
    if k_painel == 3
        set(h_im,'AlphaData',double(mask_interior));
        set(ax_painel,'Color','w');
    end
    set(ax_painel,'YDir','reverse','FontName','Times New Roman', ...
        'FontSize',13,'FontWeight','bold','LineWidth',1.1,'Box','on');
    axis(ax_painel,'equal');
    xlim(ax_painel,[xi xf]); ylim(ax_painel,[zi zf]);
    if k_painel < 3
        colormap(ax_painel,jet(256));
        caxis(ax_painel,limites_painel);
    else
        % Mesma escala divergente das figuras individuais padronizadas.
        n_cores_painel = 256;
        metade_painel = n_cores_painel/2;
        cmap_painel = [linspace(0,1,metade_painel)' linspace(0,1,metade_painel)' ones(metade_painel,1); ...
                       ones(metade_painel,1) linspace(1,0,metade_painel)' linspace(1,0,metade_painel)'];
        colormap(ax_painel,cmap_painel);
        caxis(ax_painel,[-limite_residuo limite_residuo]);
    end
    hold(ax_painel,'on');
    plot(ax_painel,x,interf1,'k-','LineWidth',2);
    plot(ax_painel,x,interf2,'k-','LineWidth',2);
    hold(ax_painel,'off');
    title(ax_painel,titulos_painel{k_painel}, ...
        'FontName','Times New Roman','FontSize',16,'FontWeight','bold');
    xlabel(ax_painel,'Horizontal distance (m)', ...
        'FontName','Times New Roman','FontSize',14,'FontWeight','bold');
    ylabel(ax_painel,'Depth (m)', ...
        'FontName','Times New Roman','FontSize',14,'FontWeight','bold');
    cb_painel = colorbar(ax_painel,'eastoutside');
    set(cb_painel,'FontName','Times New Roman','FontSize',12, ...
        'FontWeight','bold');
    if k_painel < 3
        cb_painel.Label.String = 'Pressure (Pa)';
    else
        cb_painel.Label.String = 'Pressure difference (Pa)';
    end
    set(cb_painel.Label,'FontName','Times New Roman', ...
        'FontSize',13,'FontWeight','bold');
    % Colorbar pode reduzir o mapa; repoe o posicionamento igual dos tres.
    set(ax_painel,'Position',posicoes_painel(k_painel,:));
end
set(fig11,'PaperPositionMode','auto');
drawnow;
clear campos_painel titulos_painel limites_painel limite_residuo ...
      k_painel ax_painel cb_painel dados_painel h_im posicoes_painel;

%% =========================================================================
% 25. SALVAMENTO DAS FIGURAS
% =========================================================================
if salvar_figuras

    exportar_figura(fig1,'01_malha_regular');
    exportar_figura(fig2,'02_geometria_horst');
    exportar_figura(fig3,'03_pressao_inicial');
    exportar_figura(fig4,'04_pressao_monte_carlo');
    exportar_figura(fig4,'horst_mc');
    exportar_figura(fig5,'05_pressao_diferencas_finitas');
    exportar_figura(fig5,'horst_fdm');
    exportar_figura(fig6,'06_termo_fonte');
    exportar_figura(fig7,'07_correcao_poisson');
    exportar_figura(fig8,'08_campo_final_laplace_poisson');
    exportar_figura(fig9,'09_diferenca_MC_DF');
    exportar_figura(fig9,'horst_difference');
    exportar_figura(fig10,'10_correlacao_MC_DF');
    exportar_figura(fig11,'11_HORST_PAINEL_DF_MC_DIFERENCA');

end
%% =========================================================================
% 26. SALVAMENTO DOS DADOS
% =========================================================================
if salvar_dados

    save('resultados_modelagem_horst.mat', ...
        'x','z','X','Z', ...
        'interf1','interf2','interf3','interf4', ...
        'mask_interior','mask_borda','mask_nucleo', ...
        'P_contorno','P_inicial','P_DF','P_MC_Laplace','P_MC', ...
        'P_fonte_DF','P_fonte_MC','P_Poisson_DF','P_Poisson_MC', ...
        'P_DF_final','P_MC_final','P_final','diferenca', ...
        'rho1','rho2','rho3','rho4','g', ...
        'nw','beta','tol','max_iter', ...
        'erro_DF','erro_Poisson', ...
        'erro_abs_max','mae','rmse', ...
        'erro_relativo_medio','erro_relativo_global','R');

end
%% =========================================================================
% 27. TEMPO TOTAL DE EXECUCAO
% =========================================================================
tempo_total = toc; fprintf('\nTempo total de execucao: %.2f segundos\n',tempo_total);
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