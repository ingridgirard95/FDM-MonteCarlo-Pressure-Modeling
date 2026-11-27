% SINCLINAL: geometria de Sinclina_Final2(1).m (Paulo, 27/01/2026).
% Adaptacao MC x DF: Ingrid Girard Sanches.
% Execute este arquivo inteiro. MATLAB R2016b ou posterior.
% Autocontido: nao necessita grid_RW.m, walk4.m nem pdfcrop.
% As interfaces, densidades e P=rho*g*z sao preservados da referencia.
% REVISAO: contorno Dirichlet em TODO o volume-alvo, como na imagem MC.
% Neumann no topo nao reproduz o campo azul de referencia.
% Todos os passeios sao absorvidos nos nos externos do volume-alvo.
% A geometria do sinclinal de Paulo permanece preservada.
% Neumann/Dirichlet sao condicoes matematicas; nao comprovam permeabilidade hidraulica.
%
% Laplace: Delta L=0, Dirichlet L=g em todo o contorno.
% Correcao: Delta Q=f, Dirichlet Q=0 em todo o contorno.
% Final: U=L+beta*Q, Delta U=beta*f, Dirichlet U=g.
% Sem reflexao: passeios param ao atingir qualquer fronteira externa.
% A fonte acumula tambem durante esses passos de permanencia.
% f=d2L/dxdz e beta=0.15 sao HERDADOS do codigo atual da Ingrid.
% Essa escolha nao constitui uma derivacao da fonte de Beltrami-Michell.
% MC e DF usam a mesma fonte f calculada de L_DF: comparacao condicional
% a essa fonte, sem uma segunda estimativa ruidosa das suas derivadas.
clear; clc; close all;
rng(42,'twister'); tic;

%% 1. Configuracao
xi=0; xf=1000; dx=10; zi=0; zf=1000; dz=10;
x=xi:dx:xf; z=zi:dz:zf; nx=numel(x); nz=numel(z);
[X,Z]=meshgrid(x,z); h=dx;
assert(dx==dz,'O passeio de quatro direcoes exige dx=dz.');
nw=200;                 % Padrao comparativo: 200 passeios por no
max_passos=100000;      % Aborta em vez de truncar passeios
omega=1.7; max_iter=30000;
tol_residuo=1e-6;       % Defeito do stencil em Pa (h^2*residuo da PDE)
beta=0.15;             % Mantido do codigo atual; beta=0 compara so Laplace
salvar_figuras=true;
pasta=fullfile(pwd,'resultados_sinclinal_referencia_MC_verificada');
if ~exist(pasta,'dir'), mkdir(pasta); end

%% 2. Geometria e propriedades: exatamente a referencia recebida
x0=0.5*xf; sx=0.2*xf; zk=0.25*zf; zB=0.5*zf;
interf_fundo=zB+zk*exp(-(x-x0).^2/sx^2);
interf_meio=min(interf_fundo)*ones(1,nx);
zk_sup1=0.05*zf; zk_sup2=0*zf;
interf_sup=(interf_meio(1)-zk_sup1)*ones(1,nx);
interf_topo=(min(interf_sup)-zk_sup2)*ones(1,nx);
rho1=700; rho2=3000; rho3=5000; rho4=7000; g=9.81;
interfaces=[interf_topo; interf_sup; interf_meio; interf_fundo];
% Nao separar artificialmente interfaces coincidentes por meia celula.
fprintf('Camada rho3: espessura %.2f m (interfaces coincidentes).\n',zk_sup2);

%% 3. Regioes explicitas: zero de pressao nao identifica um no desconhecido
mask_sinclinal=(Z>repmat(interf_meio,nz,1)) & ...
               (Z<repmat(interf_fundo,nz,1));
assert(~any(mask_sinclinal(1,:)) && ~any(mask_sinclinal(end,:)) && ...
       ~any(mask_sinclinal(:,1)) && ~any(mask_sinclinal(:,end)), ...
       'O volume deve fechar antes dos limites da malha.');
nos=find(mask_sinclinal); N=numel(nos);
assert(N>0,'Nenhum no interno.');
P_referencia=zeros(nz,nx);
for j=1:nz
    for i=1:nx
        if z(j)<=interf_topo(i)
            P_referencia(j,i)=rho4*g*z(j);
        elseif z(j)<=interf_sup(i)
            P_referencia(j,i)=rho3*g*z(j);
        elseif z(j)<=interf_meio(i)
            P_referencia(j,i)=rho1*g*z(j);
        elseif z(j)>=interf_fundo(i)
            P_referencia(j,i)=rho2*g*z(j);
        end
    end
end
P_inicial=P_referencia;
% Todos os nos do corpo, incluindo os adjacentes ao exterior, sao incognitas.
% O contorno discretizado consiste nos vizinhos EXTERNOS: nao erodir o corpo.
mask_borda_externa=~mask_sinclinal & ...
    conv2(double(mask_sinclinal),[0 1 0;1 0 1;0 1 0],'same')>0;
assert(all(isfinite(P_referencia(~mask_sinclinal))));
fprintf('Nos internos comuns a MC e DF: %d\n',N);
% Classificacao por aresta: cada um dos quatro movimentos tem um destino.
% Interior -> vizinho; topo impermeavel -> proprio no; base -> no conhecido.
V=repmat(nos,1,4)+repmat([1 nz -1 -nz],N,1);
externo=~mask_sinclinal(V);
refletir=false(size(externo)); % Dirichlet em topo, base e flancos
absorver=externo;
assert(nnz(absorver)>0,'Volume sem borda Dirichlet.');
V_efetivo=V;
origem=repmat(nos,1,4);
V_efetivo(refletir)=origem(refletir);
% Nos externos: valores de pressao conhecidos de P_referencia.
mask_topo_imperm=false(nz,nx); mask_base_perm=false(nz,nx);
mask_topo_imperm(V(refletir))=true;
mask_base_perm(V(absorver))=true;
mapa_nos=zeros(nz,nx); mapa_nos(nos)=1:N;
% Geometria de visualizacao: corpo inclui incognitas e vizinhos de contorno.
mask_corpo=mask_sinclinal | mask_borda_externa;
mask_int=mask_sinclinal; mask_borda=mask_borda_externa;
mask_inside=mask_sinclinal;
fprintf('Contorno DIRICHLET (Paulo): %d arestas refletoras e %d absorventes.\n', ...
    nnz(refletir),nnz(absorver));

%% 4. Laplace por DF: SOR vermelho/preto, stencil de cinco pontos
[P_Laplace,iter_Laplace,res_Laplace]=resolver_df( ...
    P_referencia,zeros(nz,nx),mask_sinclinal,V_efetivo,refletir,h,omega,max_iter,tol_residuo);

%% 5. Fonte mista herdada: usa valores Dirichlet reais no contorno
% Nao substituir o topo por ghost refletido no caso Dirichlet.
P_ext=P_Laplace;
% Derivadas e fonte somente no volume-alvo; exterior nao representa fonte.
dPdx=zeros(nz,nx); dPdz=zeros(nz,nx); P_fonte=zeros(nz,nx);
dPdx(nos)=(P_ext(nos+nz)-P_ext(nos-nz))/(2*dx);
dPdz(nos)=(P_ext(nos+1)-P_ext(nos-1))/(2*dz);
P_fonte(nos)=(P_ext(nos+nz+1)-P_ext(nos-nz+1) ...
             -P_ext(nos+nz-1)+P_ext(nos-nz-1))/(4*dx*dz);
% Fonte mantida por compatibilidade, nao derivada aqui de Beltrami-Michell.
% Saltos dos dados Dirichlet podem afetar a fonte junto a base.

%% 6. Poisson por DF: Neumann zero no topo e Dirichlet zero na base
[P_Poisson,iter_Poisson,res_Poisson]=resolver_df( ...
    zeros(nz,nx),P_fonte,mask_sinclinal,V_efetivo,refletir,h,omega,max_iter,tol_residuo);
P_DF=P_Laplace+beta*P_Poisson;
% Nao cortar valores negativos: um corte alteraria a equacao resolvida.

%% 7. MC: quatro vizinhos equiprovaveis, parada em mascara fixa
% A referencia preenche M durante o loop e testa M(next)~=0. Aqui os valores
% ja estimados nao viram fronteira: cada passeio chega ao contorno original.
% Para Delta Q=f: Q(s)=E[-h^2/4 * soma f(S_k)], k=0,...,tau-1.
% A fonte e acumulada ANTES de cada passo, inclusive no ponto inicial.
P_MC_Laplace=P_referencia; P_MC_Poisson=zeros(nz,nx);
P_MC=P_referencia;
EP_Laplace=zeros(nz,nx); EP_Poisson=zeros(nz,nx); EP_final=zeros(nz,nx);
passos_medios=zeros(N,1);
for ponto=1:N
    inicio=nos(ponto); pos=repmat(inicio,nw,1);
    ativo=true(nw,1); soma_f=zeros(nw,1);
    terminais=zeros(nw,1); passos=zeros(nw,1);
    while any(ativo)
        ids=find(ativo);
        if any(passos(ids)>=max_passos)
            error('Passeio excedeu max_passos. Aumente o limite; nao truncar.');
        end
        soma_f(ids)=soma_f(ids)-(h^2/4)*P_fonte(pos(ids));
        direcao=randi(4,numel(ids),1);
        linhas=mapa_nos(pos(ids));
        arestas=sub2ind([N 4],linhas,direcao);
        pos(ids)=V_efetivo(arestas); % reflexao = permanencia no no
        passos(ids)=passos(ids)+1;
        terminou=~mask_sinclinal(pos(ids));
        fim=ids(terminou);
        terminais(fim)=P_referencia(pos(fim));
        ativo(fim)=false;
    end
    amostras_final=terminais+beta*soma_f;
    P_MC_Laplace(inicio)=mean(terminais);
    P_MC_Poisson(inicio)=mean(soma_f);
    P_MC(inicio)=mean(amostras_final);
    EP_Laplace(inicio)=std(terminais,0)/sqrt(nw);
    EP_Poisson(inicio)=std(soma_f,0)/sqrt(nw);
    % EP da soma considera a covariancia, pois sao os MESMOS passeios.
    EP_final(inicio)=std(amostras_final,0)/sqrt(nw);
    passos_medios(ponto)=mean(passos);
    if mod(ponto,100)==0 || ponto==N
        fprintf('MC: %d/%d nos\n',ponto,N);
    end
end

%% 8. Comparacoes somente nos mesmos nos internos
metricas_Laplace=metricas(P_MC_Laplace(nos),P_Laplace(nos));
metricas_Poisson=metricas(P_MC_Poisson(nos),P_Poisson(nos));
metricas_final=metricas(P_MC(nos),P_DF(nos));
etapas={'Laplace';'Correcao_Poisson';'Campo_final'};
dados=[metricas_Laplace;metricas_Poisson;metricas_final];
Tabela=table(etapas,dados(:,1),dados(:,2),dados(:,3),dados(:,4),dados(:,5), ...
    'VariableNames',{'Etapa','MAE_Pa','RMSE_Pa','Max_abs_Pa','MAPE_pct','R'});
disp(Tabela);
fprintf('DF Laplace: %d iteracoes; defeito %.3e Pa\n',iter_Laplace,res_Laplace);
fprintf('DF Poisson: %d iteracoes; defeito %.3e Pa\n',iter_Poisson,res_Poisson);
fprintf('Erro padrao medio MC final: %.3e Pa\n',mean(EP_final(nos)));
% MAPE: media dos erros relativos ponto a ponto; zeros DF sao excluidos.
% A correlacao nao substitui RMSE nem valida a formulacao fisica da fonte.
writetable(Tabela,fullfile(pasta,'metricas_MC_DF.csv'));
% Verificacao independente da composicao e dos contornos.
res_final=max(abs(sum(P_DF(V_efetivo),2)-4*P_DF(nos)-beta*h^2*P_fonte(nos)));
assert(res_final<=(1+abs(beta))*tol_residuo+1e-7, ...
    'Campo final nao satisfaz o stencil misto.');
assert(isequal(P_DF(mask_base_perm),P_referencia(mask_base_perm)));
% Nao ha arestas refletidas neste modelo Dirichlet.
fprintf('Defeito do campo final: %.3e Pa\n',res_final);
resumo=fopen(fullfile(pasta,'resumo_execucao.txt'),'w');
if resumo<0, error('Nao foi possivel criar o resumo da execucao.'); end
fprintf(resumo,'Sinclinal: Dirichlet em todas as fronteiras do alvo.\n');
fprintf(resumo,'Nos: %d; passeios/no: %d; beta: %.4f\n',N,nw,beta);
fprintf(resumo,'Laplace: %d iteracoes; defeito %.6e Pa\n',iter_Laplace,res_Laplace);
fprintf(resumo,'Poisson: %d iteracoes; defeito %.6e Pa\n',iter_Poisson,res_Poisson);
fprintf(resumo,'Final: defeito %.6e Pa; EP MC medio %.6e Pa\n',res_final,mean(EP_final(nos)));
fprintf(resumo,'rho3 possui espessura zero, como na geometria recebida.\n');
fprintf(resumo,'Fonte mista e beta herdados; requerem validacao geomecanica.\n');
fclose(resumo);

%% 9. Figuras: interfaces em todos os campos; escalas comuns por comparacao
fig=figure('Color','w');
plot(X,Z,'Color',[.8 .8 .8]); hold on;
plot(X',Z','Color',[.8 .8 .8]);
contornos(x,z,interfaces); title('Malha regular e interfaces do sinclinal');
salvar(fig,pasta,'01_malha',salvar_figuras);
fig=figure('Color','w'); hold on;
h_int=plot(X(nos),Z(nos),'r.','DisplayName','Nos resolvidos');
h_top=plot(X(mask_topo_imperm),Z(mask_topo_imperm),'ms','MarkerSize',4, ...
    'DisplayName','Ghosts de topo refletor');
h_bas=plot(X(mask_base_perm),Z(mask_base_perm),'bs','MarkerSize',4, ...
    'DisplayName','Nos absorventes da base');
contornos(x,z,interfaces); title('Geometria e contornos discretos do sinclinal');
legend([h_int h_top h_bas],'Location','best');
salvar(fig,pasta,'02_geometria_contornos',salvar_figuras);
lim_pressao=[min([P_referencia(:);P_DF(:);P_MC(:)]), ...
             max([P_referencia(:);P_DF(:);P_MC(:)])];
campos={P_inicial,P_MC_Laplace,P_Laplace,dPdx,dPdz,P_fonte, ...
        P_Poisson,P_MC_Poisson,P_DF,P_MC};
titulos={'Pressao inicial','Laplace MC','Laplace DF','Derivada em x', ...
    'Derivada em z','Fonte mista herdada','Correcao Poisson DF', ...
    'Correcao Poisson MC','Campo final DF','Campo final MC'};
lim_q=max(abs([P_Poisson(:);P_MC_Poisson(:)]));
for k=1:numel(campos)
    fig=figure('Color','w');
    campo=campos{k};
    if ismember(k,[4 5 6 7 8]), campo(~mask_sinclinal)=NaN; end
    img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo));
    hold on; colormap(jet(256));
    contornos(x,z,interfaces); title(titulos{k}); c=colorbar;
    if ismember(k,[1 2 3 9 10])
        caxis(lim_pressao); ylabel(c,'Pressao (Pa)');
    elseif ismember(k,[7 8])
        if lim_q>0, caxis([-lim_q lim_q]); end
        ylabel(c,'Correcao (Pa)');
    elseif k==6
        ylabel(c,'Fonte (Pa/m^2)');
    else
        ylabel(c,'Gradiente (Pa/m)');
    end
    salvar(fig,pasta,sprintf('%02d_campo',k+2),salvar_figuras);
end
fig=figure('Color','w');
for k=1:2
    subplot(1,2,k);
    if k==1, campo=abs(P_MC_Laplace-P_Laplace); texto='Erro absoluto Laplace';
    else, campo=abs(P_MC-P_DF); texto='Erro absoluto campo final'; end
    campo(~mask_sinclinal)=NaN;
    img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo));
    hold on; contornos(x,z,interfaces);
    title(texto); c=colorbar; ylabel(c,'Erro (Pa)'); colormap(jet(256));
end
salvar(fig,pasta,'13_erros_absolutos',salvar_figuras);
fig=figure('Color','w');
for k=1:2
    subplot(1,2,k);
    if k==1, referencia=P_Laplace; estimativa=P_MC_Laplace; texto='Laplace';
    else, referencia=P_DF; estimativa=P_MC; texto='Campo final'; end
    campo=nan(nz,nx);
    valid=mask_sinclinal & abs(referencia)>eps(max(1,max(abs(referencia(nos)))));
    campo(valid)=100*abs((estimativa(valid)-referencia(valid))./referencia(valid));
    img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo)); hold on;
    contornos(x,z,interfaces); title(['Erro relativo: ' texto]);
    c=colorbar; ylabel(c,'Erro (%)'); colormap(jet(256));
end
salvar(fig,pasta,'14_erros_relativos',salvar_figuras);
fig=figure('Color','w');
[~,ic]=min(abs(x-x0));
plot(P_Laplace(:,ic)/1e6,z,'b-',P_MC_Laplace(:,ic)/1e6,z,'b.', ...
     P_DF(:,ic)/1e6,z,'r-',P_MC(:,ic)/1e6,z,'r.');
set(gca,'YDir','reverse'); grid on;
xlabel('Pressao (MPa)'); ylabel('Profundidade (m)');
legend('Laplace DF','Laplace MC','Final DF','Final MC','Location','best');
title(sprintf('Perfil em x=%.0f m',x(ic)));
salvar(fig,pasta,'15_perfil',salvar_figuras);
fig=figure('Color','w');
subplot(1,2,1); scatter(P_DF(nos)/1e6,P_MC(nos)/1e6,10,'filled'); hold on;
lim=[min(P_DF(nos)) max(P_DF(nos))]/1e6; plot(lim,lim,'k--');
axis equal; grid on; xlabel('DF (MPa)'); ylabel('MC (MPa)'); title('Campo final');
subplot(1,2,2); C=corrcoef(P_DF(nos),P_MC(nos));
imagesc(C,[-1 1]); colorbar; axis square;
set(gca,'XTick',1:2,'YTick',1:2,'XTickLabel',{'DF','MC'},'YTickLabel',{'DF','MC'});
title('Correlacao');
salvar(fig,pasta,'16_correlacao',salvar_figuras);
fig=figure('Color','w'); campo=EP_final; campo(~mask_sinclinal)=NaN;
img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo));
hold on; contornos(x,z,interfaces); colorbar;
title('Erro padrao MC do campo final (Pa)');
salvar(fig,pasta,'17_erro_padrao_MC',salvar_figuras);
%% 10. Figura para o artigo: CAMPO COMPLETO, sem ocultar camadas externas
% DF e MC apresentam os mesmos valores de referencia fora do volume-alvo.
% Somente a diferenca e restrita ao volume-alvo. Escalas em MPa.
assert(isequal(P_DF(~mask_sinclinal),P_referencia(~mask_sinclinal)), ...
    'As camadas externas do campo DF foram modificadas.');
assert(isequal(P_MC(~mask_sinclinal),P_referencia(~mask_sinclinal)), ...
    'As camadas externas do campo MC foram modificadas.');
assert(max(abs(P_MC(nos)-P_MC_Laplace(nos)-beta*P_MC_Poisson(nos)))<1e-6, ...
    'Campo final MC nao coincide com Laplace + beta*Poisson.');
assert(max(abs(P_DF(nos)-P_Laplace(nos)-beta*P_Poisson(nos)))<1e-6, ...
    'Campo final DF nao coincide com Laplace + beta*Poisson.');

P_final_DF=P_DF; P_final_MC=P_MC;
Diferenca_Final_MC_menos_DF=P_final_MC-P_final_DF;
Diferenca_Final_MC_menos_DF(~mask_sinclinal)=NaN;
limites=[min([P_final_DF(:);P_final_MC(:)]), ...
         max([P_final_DF(:);P_final_MC(:)])]/1e6;
if limites(1)==limites(2), limites=limites+[-1e-6 1e-6]; end
amplitude=max(abs(Diferenca_Final_MC_menos_DF(nos)))/1e6;
if amplitude==0, amplitude=1e-6; end
rampa=linspace(0,1,128)';
mapa_divergente=[rampa rampa ones(128,1); ...
    ones(128,1) flipud(rampa) flipud(rampa)];

fig=figure('Color','w','Position',[80 80 1500 550]);
for painel=1:3
    ax=subplot(1,3,painel);
    if painel==1
        campo=P_final_DF/1e6;
        titulo='(a) Final - Finite Differences';
    elseif painel==2
        campo=P_final_MC/1e6;
        titulo=sprintf('(b) Final - Monte Carlo (%d walks/node)',nw);
    else
        campo=Diferenca_Final_MC_menos_DF/1e6;
        titulo='(c) Monte Carlo - Finite Differences';
    end
    img=imagesc(ax,x,z,campo);
    set(img,'AlphaData',isfinite(campo));
    hold(ax,'on');
    plot(ax,x,interf_meio,'k-','LineWidth',1.0);
    plot(ax,x,interf_fundo,'k--','LineWidth',1.0);
    axis(ax,'equal'); xlim(ax,[xi xf]); ylim(ax,[zi zf]);
    set(ax,'YDir','reverse');
    xlabel(ax,'Distance (m)'); ylabel(ax,'Depth (m)');
    title(ax,titulo,'FontSize',10);
    if painel<3
        colormap(ax,jet(256)); caxis(ax,limites);
        cb=colorbar(ax); ylabel(cb,'Pressure (MPa)');
    else
        set(ax,'Color',[0.94 0.94 0.94]);
        colormap(ax,mapa_divergente); caxis(ax,[-amplitude amplitude]);
        cb=colorbar(ax); ylabel(cb,'MC - FD (MPa)');
    end
end
set(fig,'PaperPositionMode','auto');
print(fig,fullfile(pasta,'FIGURA_5_SINCLINAL_FINAL'),'-dpng','-r300');
savefig(fig,fullfile(pasta,'FIGURA_5_SINCLINAL_FINAL.fig'));

% Figuras individuais com campo geologico completo (referencia visual).
for painel=1:2
    fig=figure('Color','w','Position',[100 100 1000 800]);
    if painel==1
        campo=P_final_DF; nome='sinclinal_fdm';
        titulo='Final pressure distribution - Finite Differences';
    else
        campo=P_final_MC; nome='sinclinal_mc';
        titulo='Final pressure distribution - Monte Carlo';
    end
    imagesc(x,z,campo); axis equal; xlim([xi xf]); ylim([zi zf]);
    set(gca,'YDir','reverse'); colormap(jet(256));
    caxis(limites*1e6); cb=colorbar; ylabel(cb,'Pressure (Pa)');
    xlabel('Distance (m)'); ylabel('Depth (m)'); title(titulo);
    print(fig,fullfile(pasta,nome),'-dpng','-r300');
end
fig=figure('Color','w');
img=imagesc(x,z,Diferenca_Final_MC_menos_DF/1e6);
set(img,'AlphaData',isfinite(Diferenca_Final_MC_menos_DF));
set(gca,'Color',[0.94 0.94 0.94],'YDir','reverse');
axis equal; xlim([xi xf]); ylim([zi zf]);
colormap(mapa_divergente); caxis([-amplitude amplitude]);
cb=colorbar; ylabel(cb,'MC - FD (MPa)');
xlabel('Distance (m)'); ylabel('Depth (m)');
title('Signed difference of final fields');
print(fig,fullfile(pasta,'sinclinal_difference'),'-dpng','-r300');

fprintf('FIGURA 5 exportada. RMSE final = %.6e Pa; R = %.6f\n', ...
    metricas_final(2),metricas_final(5));

save(fullfile(pasta,'SINCLINAL_resultados.mat'),'x','z','interfaces', ...
    'mask_sinclinal','mask_borda_externa','mask_topo_imperm','mask_base_perm', ...
    'mask_corpo','mask_int','mask_borda','mask_inside','V_efetivo','refletir', ...
    'interf_topo','interf_sup','interf_meio','interf_fundo','P_referencia','P_Laplace', ...
    'P_fonte','P_Poisson','P_DF','P_MC_Laplace','P_MC_Poisson','P_MC', ...
    'EP_Laplace','EP_Poisson','EP_final','Tabela','nw','beta', ...
    'iter_Laplace','iter_Poisson','res_Laplace','res_Poisson','res_final', ...
    'passos_medios','P_final_DF','P_final_MC','Diferenca_Final_MC_menos_DF','dPdx','dPdz','g','rho1','rho2','rho3','rho4','dx','dz','omega');
fprintf('Resultados em: %s\n',pasta); toc;

%% Funcoes locais
function [U,it,res]=resolver_df(contorno,f,mask,V,refletir,h,w,maxit,tol)
    U=contorno;
    % Inicializar por media dos dados absorventes, nao das camadas isoladas.
    nos=find(mask); origem=repmat(nos,1,4);
    absorventes=(V~=origem) & ~mask(V);
    assert(any(absorventes(:)),'O volume precisa de contorno Dirichlet.');
    U(mask)=mean(contorno(V(absorventes)));
    [nr,nc]=size(U); [col,row]=meshgrid(1:nc,1:nr);
    paridade=mod(row(nos)+col(nos),2);
    grau=4-sum(refletir,2);
    assert(all(grau>0),'No completamente isolado.');
    res=Inf;
    for it=1:maxit
        for cor=0:1
            ids=find(paridade==cor); p=nos(ids);
            % Remover a contribuicao de U(p) nos vizinhos refletidos:
            % (4-r)*U(p)=soma dos vizinhos nao refletidos-h^2*f(p).
            valores=U(V(ids,:)); valores(refletir(ids,:))=0;
            alvo=(sum(valores,2)-h^2*f(p))./grau(ids);
            U(p)=U(p)+w*(alvo-U(p));
        end
        defeito=sum(U(V),2)-4*U(nos)-h^2*f(nos);
        res=max(abs(defeito));
        if res<tol, break; end
    end
    if res>=tol, error('DF nao convergiu: defeito %.3e Pa.',res); end
    assert(isequal(U(~mask),contorno(~mask)),'Campo externo foi alterado.');
end

function m=metricas(mc,df)
    e=mc-df; valid=abs(df)>eps(max(1,max(abs(df))));
    if any(valid), mape=100*mean(abs(e(valid)./df(valid))); else, mape=NaN; end
    if std(mc)>0 && std(df)>0, C=corrcoef(mc,df); R=C(1,2); else, R=NaN; end
    m=[mean(abs(e)),sqrt(mean(e.^2)),max(abs(e)),mape,R];
end

function contornos(x,z,interfaces)
    % Interfaces superiores continuam horizontais; sem preenchimento vermelho
    % artificial sobre o mapa quantitativo de pressao.
    plot(x,interfaces(1:2,:)','k-','LineWidth',1.0,'HandleVisibility','off');
    ht=plot(x,interfaces(3,:),'k-','LineWidth',2.0,'DisplayName','Topo Dirichlet');
    hb=plot(x,interfaces(4,:),'k--','LineWidth',2.0,'DisplayName','Base Dirichlet');
    legend([ht hb],'Location','best');
    axis equal; xlim([x(1) x(end)]); ylim([z(1) z(end)]);
    set(gca,'YDir','reverse'); xlabel('Distancia (m)'); ylabel('Profundidade (m)');
end

function salvar(fig,pasta,nome,habilitado)
    if habilitado
        print(fig,fullfile(pasta,nome),'-dpng','-r300');
        savefig(fig,fullfile(pasta,[nome '.fig']));
        set(fig,'PaperPositionMode','auto');
        print(fig,fullfile(pasta,nome),'-dpdf','-bestfit');
    end
end