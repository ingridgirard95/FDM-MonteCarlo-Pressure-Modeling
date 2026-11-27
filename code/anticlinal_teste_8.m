% ANTICLINAL: revisao do espalhamento lateral e diagnostico do volume-alvo.
% Geometria anticlinal original preservada; nao e o sinclinal.
% Adaptacao MC x DF: Ingrid Girard Sanches.
% Execute este arquivo inteiro. MATLAB R2016b ou posterior.
% Autocontido: nao necessita grid_RW.m, walk4.m nem pdfcrop.
% As interfaces, densidades e P=rho*g*z sao preservados da referencia.
% REVISAO: comparacao DF x MC do campo final, seguindo o Graben.
% Contorno Dirichlet mantido; fechamento lateral do volume e opcional.
% Dirichlet em TODO o contorno do alvo, incluindo os flancos fechados.
% Alternativa de estudo: Neumann zero no topo e Dirichlet na base.
% A classificacao por aresta aplica-se aos flancos curvos.
% A geometria anticlinal segue as interfaces do codigo recebido.
% Neumann/Dirichlet sao condicoes matematicas; nao comprovam permeabilidade hidraulica.
%
% Dirichlet original: Delta L=0 com L=g em toda borda; Delta Q=f com Q=0.
% Campo final U=L+beta*Q; Delta U=beta*f.
% Uma tentativa refletida permanece no no atual nos dois metodos.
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
nw=200;                 % Mesmo numero de passeios por ponto do graben_teste_2.m
max_passos=100000;      % Aborta em vez de truncar passeios
omega=1.7; max_iter=30000;
tol_residuo=1e-6;       % Defeito do stencil em Pa (h^2*residuo da PDE)
beta=0.15;             % Mantido do codigo atual; beta=0 compara so Laplace
tipo_contorno='dirichlet_paulo'; % contorno original preservado
% Para investigar confinamento estrutural, use fechamento_lateral=true.
% Isso ALTERA o dominio resolvido (nao apenas a figura) e requer justificativa.
fechamento_lateral=true;
fracao_relevo_minimo=0.20; % fecha alvo quando relevo < 20%% do maximo
% tipo_contorno='misto_neumann_topo'; % teste separado, NAO reproduz o campo
salvar_figuras=true;
pasta=fullfile(pwd,'ANTICLINAL_CAMPO_INTERNO_PADRAO_GRABEN');
if ~exist(pasta,'dir'), mkdir(pasta); end

%% 2. Geometria e propriedades: exatamente a referencia recebida
x0=0.5*xf; sx=0.2*xf; zk=0.25*zf; zB=0.70*zf;
interf_meio=zB-zk*exp(-((x-x0).^2)/(sx^2)); % topo do alvo anticlinal
interf_fundo=max(interf_meio)*ones(1,nx);  % base plana, conforme Paulo
zk3=0.20*zf; zB3=zB-zk+200;
interf_sup=zB3-zk3*exp(-((x-x0).^2)/(sx^2));
zk4=0.15*zf; zB4=zB3-zk3+100;
interf_topo=zB4-zk4*exp(-((x-x0).^2)/(sx^2));
rho1=700; rho2=3000; rho3=5000; rho4=7000; g=9.81;
interfaces=[interf_topo;interf_sup;interf_meio;interf_fundo];
% Estes valores sao parametros sinteticos, nao calibracao de rocha real.

%% 3. Regioes explicitas: zero de pressao nao identifica um no desconhecido
% Fechamento lateral definido pelo relevo estrutural, sem redesenhar interfaces.
% A geometria curva e a base permanecem exatamente as originais.
% Nos flancos abaixo do limiar, a regiao passa a ser camada externa conhecida.
relevo=interf_fundo-interf_meio;
if fechamento_lateral
    colunas_alvo=relevo>=fracao_relevo_minimo*max(relevo);
else
    colunas_alvo=true(1,nx); % referencia: dominio original sem fechamento
end
mask_anticlinal=(Z>repmat(interf_meio,nz,1)) & ...
               (Z<repmat(interf_fundo,nz,1)) & repmat(colunas_alvo,nz,1);
fprintf('Alvo estrutural em x = %.0f a %.0f m.\n', ...
    min(x(colunas_alvo)),max(x(colunas_alvo)));
assert(~any(mask_anticlinal(1,:)) && ~any(mask_anticlinal(end,:)) && ...
       ~any(mask_anticlinal(:,1)) && ~any(mask_anticlinal(:,end)), ...
       'O volume deve fechar antes dos limites da malha.');
nos=find(mask_anticlinal); N=numel(nos);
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
        elseif ~mask_anticlinal(j,i)
            % Flanco exterior ao alvo fechado: nao deixar pressao zero artificial.
            P_referencia(j,i)=rho1*g*z(j);
        end
    end
end
P_inicial=P_referencia;
% Todos os nos do corpo, incluindo os adjacentes ao exterior, sao incognitas.
% O contorno discretizado consiste nos vizinhos EXTERNOS: nao erodir o corpo.
mask_borda_externa=~mask_anticlinal & ...
    conv2(double(mask_anticlinal),[0 1 0;1 0 1;0 1 0],'same')>0;
assert(all(isfinite(P_referencia(~mask_anticlinal))));
fprintf('Nos internos comuns a MC e DF: %d\n',N);
% Classificacao por aresta: cada um dos quatro movimentos tem um destino.
% Interior -> vizinho; topo impermeavel -> proprio no; base -> no conhecido.
V=repmat(nos,1,4)+repmat([1 nz -1 -nz],N,1);
externo=~mask_anticlinal(V);
MEIO=repmat(interf_meio,nz,1);
if strcmp(tipo_contorno,'dirichlet_paulo')
    refletir=false(size(externo));
elseif strcmp(tipo_contorno,'misto_neumann_topo')
    refletir=externo & Z(V)<=MEIO(V);
else
    error('tipo_contorno desconhecido.');
end
absorver=externo & ~refletir;
FUNDO=repmat(interf_fundo,nz,1);
if strcmp(tipo_contorno,'misto_neumann_topo')
    assert(all(Z(V(absorver))>=FUNDO(V(absorver))), ...
        'Vizinho externo sem classificacao de contorno.');
end
V_efetivo=V;
origem=repmat(nos,1,4);
V_efetivo(refletir)=origem(refletir);
% No externo de topo e ghost, nao pressao imposta pela camada sobrejacente.
mask_topo_imperm=false(nz,nx); mask_base_perm=false(nz,nx);
mask_topo_imperm(V(refletir))=true;
mask_base_perm(V(absorver))=true;
mapa_nos=zeros(nz,nx); mapa_nos(nos)=1:N;
% Geometria de visualizacao: corpo inclui incognitas e vizinhos de contorno.
mask_corpo=mask_anticlinal | mask_borda_externa;
mask_int=mask_anticlinal; mask_borda=mask_borda_externa;
mask_inside=mask_anticlinal;
fprintf('Condicao de contorno: %s\n',tipo_contorno);
fprintf('Contorno: %d arestas refletoras e %d absorventes.\n', ...
    nnz(refletir),nnz(absorver));

%% 4. Laplace por DF: SOR vermelho/preto, stencil de cinco pontos
[P_Laplace,iter_Laplace,res_Laplace]=resolver_df( ...
    P_referencia,zeros(nz,nx),mask_anticlinal,V_efetivo,refletir,h,omega,max_iter,tol_residuo);

%% 5. Fonte mista herdada, com extensao refletida no topo
% Nao usar a pressao da camada externa como ghost de uma borda Neumann.
% Apenas a linha ghost imediatamente acima do volume e substituida pelo
% primeiro no interno da mesma coluna: Neumann zero na face discreta.
% A base Dirichlet continua usando seus valores prescritos.
P_ext=P_Laplace;
% A extensao refletida so vale no modo misto; no Dirichlet do Paulo,
% a derivada mista usa os valores prescritos nas camadas externas.
if strcmp(tipo_contorno,'misto_neumann_topo')
for i=1:nx
    js=find(z>interf_meio(i),1,'first');
    if ~isempty(js) && js>1
        P_ext(1:js-1,i)=P_Laplace(js,i);
    end
end
end
dPdx=zeros(nz,nx); dPdz=zeros(nz,nx); P_fonte=zeros(nz,nx);
dPdx(nos)=(P_ext(nos+nz)-P_ext(nos-nz))/(2*dx);
dPdz(nos)=(P_ext(nos+1)-P_ext(nos-1))/(2*dz);
P_fonte(nos)=(P_ext(nos+nz+1)-P_ext(nos-nz+1) ...
             -P_ext(nos+nz-1)+P_ext(nos-nz-1))/(4*dx*dz);
% Fonte mista herdada: nao demonstrada como termo fisico Beltrami-Michell.

%% 6. Poisson por DF: Neumann zero no topo e Dirichlet zero na base
[P_Poisson,iter_Poisson,res_Poisson]=resolver_df( ...
    zeros(nz,nx),P_fonte,mask_anticlinal,V_efetivo,refletir,h,omega,max_iter,tol_residuo);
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
        terminou=~mask_anticlinal(pos(ids));
        fim=ids(terminou);
        terminais(fim)=P_referencia(pos(fim));
        ativo(fim)=false;
    end
    amostras_final=terminais+beta*soma_f;
    P_MC_Laplace(inicio)=mean(terminais);
    P_MC_Poisson(inicio)=mean(soma_f);
    P_MC(inicio)=mean(amostras_final);
    assert(all(isfinite(amostras_final)), 'Amostra MC nao finita.');
    EP_Laplace(inicio)=std(terminais,0)/sqrt(nw);
    EP_Poisson(inicio)=std(soma_f,0)/sqrt(nw);
    % EP da soma considera a covariancia, pois sao os MESMOS passeios.
    EP_final(inicio)=std(amostras_final,0)/sqrt(nw);
    passos_medios(ponto)=mean(passos);
    if mod(ponto,100)==0 || ponto==N
        fprintf('MC: %d/%d nos\n',ponto,N);
    end
end

assert(max(abs(P_MC(nos)-(P_MC_Laplace(nos)+beta*P_MC_Poisson(nos))))<1e-6, ...
    'Falha na composicao do campo final MC.');
assert(max(abs(P_DF(nos)-(P_Laplace(nos)+beta*P_Poisson(nos))))<1e-6, ...
    'Falha na composicao do campo final DF.');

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
assert(isequal(P_MC(~mask_anticlinal),P_referencia(~mask_anticlinal)), ...
    'MC modificou as camadas externas.');
assert(isequal(P_DF(~mask_anticlinal),P_referencia(~mask_anticlinal)), ...
    'DF modificou as camadas externas.');
assert(all(isfinite(P_DF(nos))) && all(isfinite(P_MC(nos))), ...
    'Pressao nao finita no volume.');
% Fluxo zero do ghost refletido e imposto pelas arestas V_efetivo.
fprintf('Defeito do campo final: %.3e Pa\n',res_final);
resumo=fopen(fullfile(pasta,'resumo_execucao.txt'),'w');
if resumo<0, error('Nao foi possivel criar o resumo da execucao.'); end
fprintf(resumo,'Anticlinal: contorno %s.\n',tipo_contorno);
fprintf(resumo,'Fechamento lateral: %d; limiar de relevo: %.3f.\n', ...
    fechamento_lateral,fracao_relevo_minimo);
fprintf(resumo,'Nos: %d; passeios/no: %d; beta: %.4f\n',N,nw,beta);
fprintf(resumo,'Laplace: %d iteracoes; defeito %.6e Pa\n',iter_Laplace,res_Laplace);
fprintf(resumo,'Poisson: %d iteracoes; defeito %.6e Pa\n',iter_Poisson,res_Poisson);
fprintf(resumo,'Final: defeito %.6e Pa; EP MC medio %.6e Pa\n',res_final,mean(EP_final(nos)));
fprintf(resumo,'Geometria anticlinal de Paulo; parametros sinteticos.\n');
fprintf(resumo,'Fonte mista e beta herdados; requerem validacao geomecanica.\n');
fclose(resumo);

%% 9. Figuras: interfaces em todos os campos; escalas comuns por comparacao
fig=figure('Color','w');
plot(X,Z,'Color',[.8 .8 .8]); hold on;
plot(X',Z','Color',[.8 .8 .8]);
contornos(x,z,interfaces); title('Malha regular e interfaces do anticlinal');
salvar(fig,pasta,'01_malha',salvar_figuras);
fig=figure('Color','w'); hold on;
h_int=plot(X(nos),Z(nos),'r.','DisplayName','Nos resolvidos');
h_top=plot(X(mask_topo_imperm),Z(mask_topo_imperm),'ms','MarkerSize',4, ...
    'DisplayName','Ghosts de topo refletor');
h_bas=plot(X(mask_base_perm),Z(mask_base_perm),'bs','MarkerSize',4, ...
    'DisplayName','Nos absorventes da base');
contornos(x,z,interfaces); title('Geometria e contornos discretos do anticlinal');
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
    if ismember(k,[4 5 6 7 8]), campo(~mask_anticlinal)=NaN; end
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
    campo(~mask_anticlinal)=NaN;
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
    valid=mask_anticlinal & abs(referencia)>eps(max(1,max(abs(referencia(nos)))));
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
fig=figure('Color','w'); campo=EP_final; campo(~mask_anticlinal)=NaN;
img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo));
hold on; contornos(x,z,interfaces); colorbar;
title('Erro padrao MC do campo final (Pa)');
salvar(fig,pasta,'17_erro_padrao_MC',salvar_figuras);
%% 10. COMPARACAO DIRETA MC x DF, LADO A LADO
% Cada par resolve o mesmo PVC e usa a mesma escala de cores em MPa.
% As metricas consideram somente os nos internos comuns, sem o exterior.
pares_DF={P_Laplace,P_Poisson,P_DF};
pares_MC={P_MC_Laplace,P_MC_Poisson,P_MC};
nomes_etapa={'Laplace','Correcao Poisson','Campo final Laplace-Poisson'};
nomes_arquivo={'18_comparacao_Laplace_MC_DF', ...
    '19_comparacao_Poisson_MC_DF','20_comparacao_Final_MC_DF'};
for etapa=1:3
    fig=figure('Color','w','Position',[100 100 1200 600]);
    df=pares_DF{etapa}/1e6; mc=pares_MC{etapa}/1e6;
    valores=[df(nos);mc(nos)];
    limites=[min(valores) max(valores)];
    if etapa==2
        amplitude=max(abs(valores));
        if amplitude==0, amplitude=1e-6; end
        limites=[-amplitude amplitude];
    elseif limites(1)==limites(2)
        margem=max(1e-6,abs(limites(1))*0.01);
        limites=limites+[-margem margem];
    end
    for painel=1:2
        subplot(1,2,painel);
        if painel==1, campo=mc; metodo='Monte Carlo';
        else, campo=df; metodo='Diferencas Finitas'; end
        % Foco no volume resolvido; camadas exteriores nao diluem a escala.
        campo(~mask_anticlinal)=NaN;
        img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo)); hold on;
        contornos(x,z,interfaces); colormap(jet(256)); caxis(limites);
        c=colorbar; ylabel(c,'Pressao / correcao (MPa)');
        title([nomes_etapa{etapa} ' - ' metodo]);
    end
    m=dados(etapa,:);
    texto=sprintf(['%d nos | %d passeios/no | RMSE = %.3e Pa | ', ...
        'Erro maximo = %.3e Pa | MAPE = %.3f %% | R = %.5f'], ...
        N,nw,m(2),m(3),m(4),m(5));
    annotation(fig,'textbox',[0.04 0.005 0.92 0.05], ...
        'String',texto,'EdgeColor','none','HorizontalAlignment','center', ...
        'Interpreter','none','FontSize',10);
    salvar(fig,pasta,nomes_arquivo{etapa},salvar_figuras);
end

%% 11. DIFERENCA COM SINAL: MC MENOS DF
% Positivo: MC > DF. Negativo: MC < DF. Nao aplicar abs().
Diferenca_Laplace_MC_menos_DF=P_MC_Laplace-P_Laplace;
Diferenca_Poisson_MC_menos_DF=P_MC_Poisson-P_Poisson;
Diferenca_Final_MC_menos_DF=P_MC-P_DF;
diferencas={Diferenca_Laplace_MC_menos_DF, ...
    Diferenca_Poisson_MC_menos_DF,Diferenca_Final_MC_menos_DF};
% Azul: negativo; branco: zero; vermelho: positivo.
rampa=linspace(0,1,128)';
mapa_divergente=[rampa rampa ones(128,1); ...
    ones(128,1) flipud(rampa) flipud(rampa)];
for etapa=1:3
    fig=figure('Color','w');
    campo=diferencas{etapa}/1e6;
    campo(~mask_anticlinal)=NaN;
    amplitude=max(abs(campo(nos)));
    if amplitude==0, amplitude=1e-6; end
    img=imagesc(x,z,campo); set(img,'AlphaData',isfinite(campo)); hold on;
    contornos(x,z,interfaces); colormap(mapa_divergente);
    caxis([-amplitude amplitude]); c=colorbar;
    ylabel(c,'MC - DF (MPa)');
    title([nomes_etapa{etapa} ': MC - DF']);
    salvar(fig,pasta,sprintf('%02d_diferenca_MC_menos_DF',20+etapa),salvar_figuras);
end

%% 12. FIGURA COMPOSTA NO PADRAO DO EXEMPLO ENVIADO
% Acima: campo final DF e campo final MC (mesma equacao, mesma escala).
% Abaixo: residuo espacial COM SINAL, P_MC - P_DF.
% O exterior no residuo nao e comparado: fica transparente/branco.
% Dentro do volume, a paleta divergente tem branco em zero.
fig=figure('Color','w','Position',[80 40 1200 1000]);
limites_pressao=[min([P_DF(:);P_MC(:)]) max([P_DF(:);P_MC(:)])]/1e6;
if limites_pressao(1)==limites_pressao(2)
    limites_pressao=limites_pressao+[-1e-6 1e-6];
end
ax1=axes('Parent',fig,'Position',[0.07 0.57 0.35 0.36]);
imagesc(ax1,x,z,P_DF/1e6); hold(ax1,'on');
plot(ax1,x,interf_meio,'k-','LineWidth',1.5);
plot(ax1,x,interf_fundo,'k--','LineWidth',1.5);
axis(ax1,'equal'); xlim(ax1,[xi xf]); ylim(ax1,[zi zf]);
set(ax1,'YDir','reverse'); colormap(ax1,jet(256)); caxis(ax1,limites_pressao);
xlabel(ax1,'Distancia horizontal, x (m)'); ylabel(ax1,'Profundidade, z (m)');
title(ax1,'(a) Campo final por Diferencas Finitas');
c=colorbar(ax1); ylabel(c,'Pressao (MPa)');
ax2=axes('Parent',fig,'Position',[0.56 0.57 0.35 0.36]);
imagesc(ax2,x,z,P_MC/1e6); hold(ax2,'on');
plot(ax2,x,interf_meio,'k-','LineWidth',1.5);
plot(ax2,x,interf_fundo,'k--','LineWidth',1.5);
axis(ax2,'equal'); xlim(ax2,[xi xf]); ylim(ax2,[zi zf]);
set(ax2,'YDir','reverse'); colormap(ax2,jet(256)); caxis(ax2,limites_pressao);
xlabel(ax2,'Distancia horizontal, x (m)'); ylabel(ax2,'Profundidade, z (m)');
title(ax2,sprintf('(b) Monte Carlo: Dirichlet no contorno - %d passeios/no',nw), ...
    'FontSize',10);
c=colorbar(ax2); ylabel(c,'Pressao (MPa)');
ax3=axes('Parent',fig,'Position',[0.31 0.12 0.35 0.36]);
campo=Diferenca_Final_MC_menos_DF/1e6;
campo(~mask_anticlinal)=NaN;
img=imagesc(ax3,x,z,campo); set(img,'AlphaData',isfinite(campo));
amplitude=max(abs(campo(nos))); if amplitude==0, amplitude=1e-6; end
axis(ax3,'equal'); xlim(ax3,[xi xf]); ylim(ax3,[zi zf]);
set(ax3,'YDir','reverse','Color',[1 1 1]);
colormap(ax3,mapa_divergente); caxis(ax3,[-amplitude amplitude]);
xlabel(ax3,'Distancia horizontal, x (m)'); ylabel(ax3,'Profundidade, z (m)');
title(ax3,'(c) Diferenca entre Monte Carlo e Diferencas Finitas');
c=colorbar(ax3); ylabel(c,'P_{MC} - P_{DF} (MPa)');
texto=sprintf(['Modelo anticlinal: (a) campo final DF; (b) campo final MC; ', ...
    '(c) residuo espacial MC - DF.\nRMSE = %.3e Pa; R = %.5f. ', ...
    'Branco fora do volume: regiao nao comparada.'],dados(3,2),dados(3,5));
annotation(fig,'textbox',[0.07 0.015 0.86 0.07],'String',texto, ...
    'EdgeColor','none','HorizontalAlignment','center','Interpreter','none');
salvar(fig,pasta,'24_comparacao_MC_DF_modelo_exemplo',salvar_figuras);

%% 13. EXPORTACAO DAS TRES FIGURAS NO PADRAO DO GRABEN
% Mesma organizacao de graben_fdm.png, graben_mc.png e graben_difference.png.
% As escalas dos dois campos finais sao identicas; a diferenca preserva sinal.
% Para evitar confundir exterior com erro zero, o residuo fora do corpo e NaN.
% Todos os mapas sao gerados em MPa, com a mesma geometria do anticlinal.
limite_comum=[min([P_DF(:);P_MC(:)]) max([P_DF(:);P_MC(:)])]/1e6;
if limite_comum(1)==limite_comum(2)
    limite_comum=limite_comum+[-1e-6 1e-6];
end
for painel=1:3
    fig_art=figure('Color','w','Position',[100 100 1100 750]);
    if painel==1
        campo_art=P_DF/1e6;
        titulo_art='(a) Campo final DF - Anticlinal';
        arquivo_art='anticlinal_fdm';
    elseif painel==2
        campo_art=P_MC/1e6;
        titulo_art=sprintf('(b) Campo final MC - Anticlinal (%d passeios/ponto)',nw);
        arquivo_art='anticlinal_mc';
    else
        campo_art=(P_MC-P_DF)/1e6;
        campo_art(~mask_anticlinal)=NaN;
        titulo_art='(c) Diferenca MC - DF - Anticlinal';
        arquivo_art='anticlinal_difference';
    end
    h_art=imagesc(x,z,campo_art);
    set(h_art,'AlphaData',isfinite(campo_art));
    hold on;
    plot(x,interf_meio,'k-','LineWidth',1.8);
    plot(x,interf_fundo,'k--','LineWidth',1.8);
    axis equal;
    xlim([xi xf]); ylim([zi zf]);
    set(gca,'YDir','reverse');
    if painel<3
        colormap(jet(256));
        caxis(limite_comum);
        c_art=colorbar; ylabel(c_art,'Pressao (MPa)');
    else
        colormap(mapa_divergente);
        max_dif=max(abs(campo_art(nos)));
        if max_dif==0, max_dif=1e-6; end
        caxis([-max_dif max_dif]);
        c_art=colorbar; ylabel(c_art,'P_{MC}-P_{DF} (MPa)');
        annotation(fig_art,'textbox',[0.12 0.005 0.76 0.045], ...
            'String',sprintf('RMSE = %.3e Pa; R = %.5f; %d nos internos', ...
            dados(3,2),dados(3,5),N), ...
            'EdgeColor','none','HorizontalAlignment','center','FontSize',10);
    end
    title(titulo_art,'FontSize',14);
    xlabel('Distancia horizontal, x (m)');
    ylabel('Profundidade, z (m)');
    if salvar_figuras
        print(fig_art,fullfile(pasta,arquivo_art),'-dpng','-r300');
    end
end

%% FIGURA 4 PARA O ARTIGO: modelo completo em (a,b), residuo apenas no alvo
fig_ieee=figure('Color','w','Position',[60 60 1600 600]);
limites_art=[min([P_DF(:);P_MC(:)]) max([P_DF(:);P_MC(:)])]/1e6;
if limites_art(1)==limites_art(2), limites_art=limites_art+[-1e-6 1e-6]; end
amp=max(abs((P_MC(nos)-P_DF(nos))/1e6));
if amp==0, amp=1e-6; end
for painel=1:3
    ax=subplot(1,3,painel);
    if painel==1
        C=P_DF/1e6; titulo='(a) Finite differences - final field';
    elseif painel==2
        C=P_MC/1e6; titulo='(b) Monte Carlo - final field';
    else
        C=nan(nz,nx); C(nos)=(P_MC(nos)-P_DF(nos))/1e6;
        titulo='(c) Monte Carlo minus finite differences';
    end
    img=imagesc(ax,x,z,C); set(img,'AlphaData',isfinite(C));
    set(ax,'Color',[0.92 0.92 0.92],'YDir','reverse'); hold(ax,'on');
    plot(ax,x,interf_meio,'k-','LineWidth',0.8);
    plot(ax,x,interf_fundo,'k--','LineWidth',0.8);
    axis(ax,'equal'); xlim(ax,[xi xf]); ylim(ax,[zi zf]);
    xlabel(ax,'Distance (m)'); ylabel(ax,'Depth (m)'); title(ax,titulo,'FontSize',11);
    if painel<3
        colormap(ax,jet(256)); caxis(ax,limites_art);
        cb=colorbar(ax); ylabel(cb,'Pressure (MPa)');
    else
        colormap(ax,mapa_divergente); caxis(ax,[-amp amp]);
        cb=colorbar(ax); ylabel(cb,'MC - FDM (MPa)');
    end
end
print(fig_ieee,fullfile(pasta,'FIGURA_4_ANTICLINAL_FINAL'),'-dpng','-r300');
savefig(fig_ieee,fullfile(pasta,'FIGURA_4_ANTICLINAL_FINAL.fig'));

%% FIGURA ADICIONAL: campo de pressao SOMENTE dentro do anticlinal
% A geometria original e mantida; nenhuma cor e imposta artificialmente.
% Os valores exibidos sao as solucoes finais efetivamente calculadas.
fig_interno=figure('Color','w','Position',[80 80 1500 550]);
campos_internos={P_DF/1e6,P_MC/1e6,(P_MC-P_DF)/1e6};
titulos_internos={'(a) Anticlinal - DF final (interior)', ...
    '(b) Anticlinal - MC final (interior)','(c) MC - DF (interior)'};
valores_internos=[P_DF(nos);P_MC(nos)]/1e6;
limites_internos=[min(valores_internos),max(valores_internos)];
if limites_internos(1)==limites_internos(2)
    limites_internos=limites_internos+[-1e-6 1e-6];
end
amplitude_interna=max(abs(P_MC(nos)-P_DF(nos)))/1e6;
if amplitude_interna==0, amplitude_interna=1e-6; end
for painel=1:3
    ax=subplot(1,3,painel);
    A=campos_internos{painel}; A(~mask_anticlinal)=NaN;
    im=imagesc(ax,x,z,A); set(im,'AlphaData',isfinite(A));
    set(ax,'YDir','reverse','Color',[1 1 1]); hold(ax,'on');
    plot(ax,x,interf_meio,'k-','LineWidth',1.4);
    plot(ax,x,interf_fundo,'k--','LineWidth',1.4);
    axis(ax,'equal'); xlim(ax,[xi xf]); ylim(ax,[zi zf]);
    xlabel(ax,'Distancia (m)'); ylabel(ax,'Profundidade (m)');
    title(ax,titulos_internos{painel},'FontSize',10);
    if painel<3
        colormap(ax,jet(256)); caxis(ax,limites_internos);
        cb=colorbar(ax); ylabel(cb,'Pressao (MPa)');
    else
        colormap(ax,mapa_divergente);
        caxis(ax,[-amplitude_interna amplitude_interna]);
        cb=colorbar(ax); ylabel(cb,'MC - DF (MPa)');
    end
end
print(fig_interno,fullfile(pasta,'ANTICLINAL_PRESSAO_DENTRO_DO_CORPO'),'-dpng','-r300');
savefig(fig_interno,fullfile(pasta,'ANTICLINAL_PRESSAO_DENTRO_DO_CORPO.fig'));

%% FIGURA REVISADA: pressao INTERNA com o mesmo criterio do graben
% Nao usar caxis global (as camadas de 5000/7000 kg/m3 escondem o contraste).
% O painel principal mostra SOMENTE os nos resolvidos no corpo anticlinal.
% Zoom vertical torna visivel a estrutura, sem deformar a geometria numerica.
% A pressao absoluta NAO e alterada. A anomalia e um diagnostico adicional.
P_topo_local = rho1*g*Z; % referencia sintetica da camada imediatamente acima
anomalia_DF = P_DF - P_topo_local;
anomalia_MC = P_MC - P_topo_local;
fig_campo=figure('Color','w','Position',[40 80 1650 700]);
limites=[min([P_DF(nos);P_MC(nos)]) max([P_DF(nos);P_MC(nos)])]/1e6;
if diff(limites)<1e-12, limites=limites+[-1e-6 1e-6]; end
anom_lim=[min([anomalia_DF(nos);anomalia_MC(nos)]) ...
          max([anomalia_DF(nos);anomalia_MC(nos)])]/1e6;
if diff(anom_lim)<1e-12, anom_lim=anom_lim+[-1e-6 1e-6]; end
for k=1:3
    ax=subplot(1,3,k);
    if k==1, A=P_DF/1e6; titulo='(a) Pressao interna DF';
    elseif k==2, A=P_MC/1e6; titulo='(b) Pressao interna MC';
    else, A=anomalia_DF/1e6; titulo='(c) Contraste interno DF - referencia superior'; end
    A(~mask_anticlinal)=NaN;
    im=imagesc(ax,x,z,A); set(im,'AlphaData',isfinite(A)); hold(ax,'on');
    plot(ax,x,interf_meio,'k-','LineWidth',1.6);
    plot(ax,x,interf_fundo,'k--','LineWidth',1.6);
    set(ax,'YDir','reverse','Color',[1 1 1]);
    xlim(ax,[min(x(any(mask_anticlinal,1))) max(x(any(mask_anticlinal,1)))]);
    ylim(ax,[min(interf_meio)-20 max(interf_fundo)+20]);
    pbaspect(ax,[1 0.8 1]); % zoom de exibicao; coordenadas preservadas
    colormap(ax,jet(256));
    if k<3, caxis(ax,limites); else, caxis(ax,anom_lim); end
    cb=colorbar(ax); ylabel(cb,'MPa');
    xlabel(ax,'x (m)'); ylabel(ax,'z (m)'); title(ax,titulo);
end
print(fig_campo,fullfile(pasta,'ANTICLINAL_CAMPO_INTERNO_VISIVEL'),'-dpng','-r300');
savefig(fig_campo,fullfile(pasta,'ANTICLINAL_CAMPO_INTERNO_VISIVEL.fig'));
fprintf('Faixa da pressao interna DF: %.3f a %.3f MPa\n', ...
    min(P_DF(nos))/1e6,max(P_DF(nos))/1e6);
fprintf('Faixa do contraste com camada superior: %.3f a %.3f MPa\n', ...
    min(anomalia_DF(nos))/1e6,max(anomalia_DF(nos))/1e6);

% Nomes de variaveis padronizados com o graben para facilitar comparacoes.
P_DF_final=P_DF;
P_MC_final=P_MC;
P_Poisson_DF=P_Poisson;
diferenca_MC_DF=P_MC_final-P_DF_final;
MAE=dados(3,1); RMSE=dados(3,2); Emax=dados(3,3);
erro_relativo_medio=dados(3,4); R=dados(3,5);
% CSV adicional de uma linha, com as metricas finais no estilo do graben.
T_final=table(N,nw,beta,MAE,RMSE,Emax,erro_relativo_medio,R, ...
    'VariableNames',{'Nos','Passeios','Beta','MAE_Pa','RMSE_Pa', ...
    'ErroMax_Pa','ErroRelMedio_pct','R'});
writetable(T_final,fullfile(pasta,'metricas_finais_anticlinal.csv'));

save(fullfile(pasta,'ANTICLINAL_resultados.mat'),'x','z','interfaces', ...
    'mask_anticlinal','mask_borda_externa','mask_topo_imperm','mask_base_perm', ...
    'mask_corpo','mask_int','mask_borda','mask_inside','V_efetivo','refletir', ...
    'interf_topo','interf_sup','interf_meio','interf_fundo','P_referencia','P_Laplace', ...
    'P_fonte','P_Poisson','P_DF','P_MC_Laplace','P_MC_Poisson','P_MC', ...
    'EP_Laplace','EP_Poisson','EP_final','Tabela','nw','beta', ...
    'Diferenca_Laplace_MC_menos_DF','Diferenca_Poisson_MC_menos_DF', ...
    'Diferenca_Final_MC_menos_DF', ...
    'iter_Laplace','iter_Poisson','res_Laplace','res_Poisson','res_final', ...
    'passos_medios','dPdx','dPdz','g','rho1','rho2','rho3','rho4','dx','dz','omega', ...
    'P_DF_final','P_MC_final','P_Poisson_DF','diferenca_MC_DF','tipo_contorno', ...
    'MAE','RMSE','Emax','erro_relativo_medio','R', ...
    'fechamento_lateral','fracao_relevo_minimo','colunas_alvo');
fprintf('Resultados em: %s\n',pasta);
fprintf('Arquivo principal: %s\n',fullfile(pasta,'ANTICLINAL_resultados.mat'));
fprintf('Figuras artigo: anticlinal_fdm.png, anticlinal_mc.png, anticlinal_difference.png\n');
toc;

%% Funcoes locais
function [U,it,res]=resolver_df(contorno,f,mask,V,refletir,h,w,maxit,tol)
    U=contorno;
    % Inicializar por media dos dados absorventes, nao das camadas isoladas.
    nos=find(mask); origem=repmat(nos,1,4);
    % V ja incorpora reflexoes; apenas destinos fora da mascara sao absorventes.
    absorventes=~mask(V);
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
        % Stencil EXATAMENTE igual ao passeio aleatorio refletor.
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
    ht=plot(x,interfaces(3,:),'k-','LineWidth',2.0,'DisplayName','Topo do volume-alvo');
    hb=plot(x,interfaces(4,:),'k--','LineWidth',2.0,'DisplayName','Base do volume-alvo');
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