# Itá — Metodologia técnica de exploração mineral orientada por dados

**Whitepaper de metodologia · versão 1.1.3 · dezembro de 2026**
*Autoria Itá. Documento técnico para geólogos de exploração, geofísicos e pesquisadores de aprendizado de máquina. A versão 1.1 incorpora uma revisão técnica independente; o histórico de mudanças fica no Apêndice A (Registro de revisão).*

> **Regra editorial deste documento.** O documento descreve o método, as decisões de projeto e os experimentos da Itá, com critérios de sucesso pré-registrados (escritos antes de ver o dado), e explica por que cada escolha foi feita. Verbos no presente ("o Prospector usa", "o Acervo guarda") descrevem o desenho do método; etapas por executar aparecem no futuro. Todo número externo leva a referência numerada [n], que aponta para a URL na seção 8. Divergências entre fontes aparecem marcadas com **⚠**. Inferências da Itá que não estão nas fontes vêm marcadas como **[inferência Itá]**. Valores calculados pela Itá a partir de dados públicos vêm marcados como **[cálculo Itá]**, junto com o método usado. Siglas: **SGB** é sempre o Serviço Geológico do Brasil (antiga CPRM); o Sistema Geodésico Brasileiro é escrito por extenso.

---

## Sumário

1. Resumo executivo
2. O problema
   - 2.1 A queda da taxa de descoberta
   - 2.2 O paradoxo brasileiro
   - 2.3 O ativo público e por que ele não é usado
3. Arquitetura Itá
   - 3.1 Acervo — ingestão e harmonização
   - 3.2 Sistemas — biblioteca de sistemas minerais
   - 3.3 Prospector — atributos, aprendizado e validação
   - 3.4 Ciclo — decisão sequencial e valor da informação
   - 3.5 Campo — sensores, plataformas e regulação de operação
   - 3.6 Território — direitos, restrições e licença social
4. Estudo de caso proposto: Projeto Alto Paranaíba
5. Segunda frente: argilas iônicas (Poços de Caldas), Quadrilátero Ferrífero e Araçuaí
6. Riscos e limitações
7. Glossário
8. Referências
- Apêndice A — Registro de revisão (v1.0 → v1.1)

---

## 1. Resumo executivo

**Tese.** Exploração mineral é um problema de decisão sob incerteza com informação cara. No Brasil, a informação mais barata — décadas de aerogeofísica, geoquímica e cartografia públicas — está disponível, é gratuita e é pouco usada de forma integrada. A Itá existe para transformar esse acervo em decisões de exploração quantificadas: onde requerer, onde medir, onde furar e quando abandonar. Cada decisão leva incerteza explícita, e a próxima medição é escolhida pelo valor de informação que ela gera por real investido.

**Contexto.** Segundo a MinEx Consulting, as descobertas mundiais caíram de 1.504 (2002–11) para 840 (2012–21). Em séries de períodos diferentes da mesma apresentação, o custo médio por descoberta subiu de US$ 65 milhões (1975–2005) para US$ 218 milhões (2011–2020) [1]; a divisão direta do gasto pelo número de descobertas dá ~US$ 115 milhões em 2002–11 e ~US$ 234 milhões em 2012–21 **[cálculo Itá]** (seção 2.1). A fatia "grassroots" dos orçamentos de exploração chegou a 21% em 2025, a menor da série [2]. O Brasil produz ~93–94% do nióbio do mundo (94,0% pela ANM [5]; ~93% pelo USGS [155]), mas a sua participação na produção mundial de terras raras (ETR) é marginal, seja qual for a fonte: 40 t de TREO em 2025 segundo a ANM [3], ou ~2.000 t segundo o USGS [4]. Ao mesmo tempo, o país tem 11,5 Mt (ANM) [3] ou 21 Mt (USGS) [4] de reservas de ETR. O Serviço Geológico do Brasil (SGB) e o MME declaram cobertura de ~90% dos escudos cristalinos com magnetometria e gamaespectrometria aéreas [157], e desde agosto de 2024 os dados de Minas Gerais são gratuitos também para empresas [7].

**Arquitetura.** Seis módulos, descritos como desenho; nenhum está em operação:

- **Acervo**: ingestão e harmonização, com nivelamento, recálculo do campo de referência com o DGRF definitivo da época de cada voo, conversão SAD-69→SIRGAS 2000, sutura de grids, *parsing* de XYZ/GDB, extração por LLM de PDFs do RIGeo com escore de confiança e linhagem de dados por valor.
- **Sistemas**: biblioteca de sistemas minerais. Carbonatito Nb–ETR–P, ETR–Ti sedimentar derivado de kamafugito (tipo Tiros), ETR em argila iônica, ferro em BIF e Li em pegmatito LCT, cada um traduzido em *proxies* mapeáveis.
- **Prospector**: atributos magnéticos pouco sensíveis à direção de magnetização (ASA, NSS, tilt calculada sobre a ASA), aprendizado positivo-não-rotulado (PU), validação espacial em blocos e por **grupo de complexos espacialmente independente** deixado de fora, e decomposição da incerteza.
- **Ciclo**: o problema é formulado como POMDP (Mern & Caers, 2023 [77]); a política usada na primeira fase é a míope, que escolhe a medição de maior valor da informação por real (VOI em R$ dividido pelo custo em R$) e só para quando nenhuma medição, nem árvore adaptativa de duas medições (a segunda escolhida conforme o resultado da primeira), vale o que custa. A política não míope (POMCPOW) entra só como comparação em simulação.
- **Campo**: pilha de sensores por tipo de depósito, enquadramento de drone no RBAC nº 100 da ANAC, modelo de parceria SisCLATEN e trado para regolito.
- **Território**: SIGMINE, unidades de conservação, terras indígenas e quilombolas, licenciamento e Lei 15.506/2026.

**Primeiro experimento.** O Projeto Alto Paranaíba é um teste retrospectivo e cego sobre a Província Ígnea do Alto Paranaíba (APIP). Os rótulos são os seis complexos carbonatíticos conhecidos (oito corpos: Salitre I–III conta como um complexo), que formam **quatro grupos espacialmente independentes** ({Catalão I, Catalão II}, {Serra Negra, Salitre I–III}, {Araxá}, {Tapira}), as intrusões menores e Pratinha I, uma anomalia magnética de ~50 km sem afloramento [42], reservada como teste. Os critérios de sucesso e de falsificação estão escritos na seção 4, *antes* de qualquer modelo ser treinado. O critério central: o modelo precisa vencer um *baseline* de um único atributo geofísico (a amplitude do sinal analítico, ASA) com métricas que não saturam. Como os complexos da APIP são anomalias magnéticas fortes, a ASA provavelmente já os reencontra; por isso o desempenho do *baseline* é calculado e publicado junto com o protocolo, os limiares de área são estreitos (0,25–0,5% da AOI) e o teste decisivo fica onde a ASA é fraca: intrusões pequenas (dezenas de nT) e Pratinha I. Se o modelo não vencer a ASA ali, o aprendizado de máquina não está acrescentando nada, e isso será dito.

**Escopo.** Este documento não traz estimativa de recurso, anúncio de descoberta nem métricas de desempenho da Itá. A taxa-base de partida vem de Simandl (2015): ~6% dos carbonatitos catalogados têm mina ativa e ~3% mina histórica, o que ele converte em ~9 em 100 para um carbonatito recém-descoberto [47]. Esse número é usado como *prior* inicial, sabendo-se que ele provavelmente superestima a taxa para intrusões cegas, porque os carbonatitos catalogados já passaram pelo mesmo viés de descoberta discutido na seção 3.3.3.

---

## 2. O problema

### 2.1 A queda da taxa de descoberta

Os números da indústria apontam todos na mesma direção:

- **Menos descobertas.** O levantamento da MinEx Consulting (Schodde, IMARC 2023) conta 1.504 descobertas no mundo em 2002–11 e 840 em 2012–21, incluindo as não reportadas estimadas. O ritmo atual é de ~50 depósitos por ano, e os depósitos Tier 1 são 2 a 3 por ano [1].
- **Mais caras.** O custo médio por descoberta, em dólares de 2023, foi de US$ 65 milhões entre 1975 e 2005 e de US$ 218 milhões entre 2011 e 2020 [1]. Os dois períodos não coincidem com os da contagem de descobertas (2002–11 e 2012–21). **[cálculo Itá]** Dividindo o gasto total pelo número de descobertas da mesma apresentação [1], nos mesmos períodos da contagem, dá ~US$ 115 milhões por descoberta em 2002–11 e ~US$ 234 milhões em 2012–21. As duas séries diferem em nível porque cobrem janelas e bases diferentes; o que importa para o argumento é a direção comum (custo por descoberta ~2× maior na década mais recente).
- **Menos exploração de base.** Segundo a S&P Global, o orçamento mundial de exploração de não ferrosos foi de US$ 12,40 bilhões em 2025, ~1% abaixo de 2024 e abaixo do pico de US$ 13,10 bilhões de 2022. A fatia *grassroots* foi de 21% (US$ 2,57 bilhões), mínima histórica, depois de 17 anos seguidos de queda [2]. A América Latina ficou com US$ 3,28 bilhões (26%). O orçamento de ETR foi de US$ 155 milhões, o maior desde 2015, e o de lítio caiu 46%, para US$ 595 milhões [2].

**[inferência Itá]** Os depósitos "fáceis" — aflorantes, com assinatura óbvia, perto de infraestrutura — já foram em grande parte achados. O que sobra está sob cobertura, em sinais fracos ou em combinações de evidências que nenhum especialista consegue integrar à mão numa escala de dezenas de milhares de km². A queda da fatia *grassroots* agrava o problema: a indústria gasta cada vez menos justamente na fase em que a informação nova tem mais valor.

### 2.2 O paradoxo brasileiro

**Nióbio: o caso em que o Brasil explorou a fundo.** Em 2025, o Brasil produziu 119.789 t de Nb₂O₅ contido (~94,0% do mundo) e detinha 66,4% das reservas mundiais. A produção vem 70% de MG e 30% de GO [5]. O USGS estima 104.000 t de Nb contido para o Brasil num total mundial de 112.000 t, ~93% [155]. Quase toda essa produção vem de complexos alcalino-carbonatíticos do Cretáceo Superior da APIP (Araxá, Catalão I e II). A exceção conhecida é Pitinga (AM), onde o Nb sai como coproduto da lavra de estanho, em liga FeNbTa; a repartição MG/GO da ANM [5] indica que essa parcela é pequena, mas ela não foi quantificada.

**Terras raras: o oposto.** As fontes divergem bastante, mas apontam a mesma conclusão:

| Indicador | ANM, Sumário Mineral 2026 [3] | USGS, MCS 2026 [4] |
|---|---|---|
| Reservas do Brasil | 11,5 Mt TREO contido (15,2% do mundo) | 21 Mt |
| Reservas mundiais | 75,8 Mt | > 85 Mt |
| Produção do Brasil 2024 | 150 t TREO | 560 t |
| Produção do Brasil 2025 | 40 t TREO (0,01% do mundo) | 2.000 t (estimada) |
| Produção mundial 2025 | — | 390.000 t |

⚠ **Divergência.** A diferença entre ANM e USGS na produção é de quase duas ordens de grandeza (40 contra 2.000 t), e nenhuma das duas fontes explica a base de cálculo. As notas internas da Itá também registram, sem verificação primária, 325,8 t em 2025 e 612,5 t em 2024 atribuídas a uma versão em português do mesmo Sumário. Nenhum desses números é usado como premissa. Por qualquer fonte, porém, o Brasil tem entre 15% e 25% das reservas declaradas e menos de 1% da produção [3][4].

A única mina de ETR em operação em 2025 era Pela Ema (Serra Verde, Minaçu-GO), que produz carbonato misto de ETR a partir de argila iônica e estava em *ramp-up*, com meta de 4,8–6,5 kt/ano de TREO até 2027 [3].

**Atividade de exploração.** Em 2025, o investimento em exploração de ETR no Brasil foi de R$ 162,4 milhões (+80,7%), mas os novos alvarás de pesquisa de ETR caíram para 516 (−62,7% sobre o pico de 1.384 em 2024). MG lidera, com 146 [28][3]. **[inferência Itá]** O padrão — dinheiro concentrado em poucos projetos avançados (Caldeira, Colossus, Carina, Araxá–St George) e queda de requerimentos novos — admite duas leituras. A mais provável é a normalização depois da corrida de requerimentos especulativos de ETR de 2023–24: o pico de 1.384 em 2024 inflou a base, e a queda para 516 é em grande parte retorno ao nível anterior. A segunda leitura, compatível com a primeira, é que a geração de alvos novos com fundamento técnico está concentrada em poucos grupos. Os dados de [28][3] não separam as duas. O argumento da Itá não depende da segunda: o ponto é que o custo de integrar o dado público (seção 2.3) recai sobre cada novo entrante.

### 2.3 O ativo público e por que ele não é usado

**O que existe.**

- A apresentação "Estado da arte do conhecimento geológico" do SGB ao MME (25/09/2024) dá cobertura de magnetometria e gamaespectrometria aéreas em ~90% dos escudos cristalinos e ~56% do território nacional, com linhas de 1.000 a 100 m [157]. Segundo a síntese do SGB, o padrão pós-2004 é de linhas de 500 m e 100 m de altura, e o banco AERO existe desde 1995 [6].
- Em Minas Gerais, o programa COMIG/CODEMIG (hoje Codemge) teve cinco programas entre 2000 e 2013, com cobertura de 100% do estado a 100 m de altura [144].
- Em fevereiro de 2024, 16 projetos aerogeofísicos de MG voados entre 2005 e 2012 (~480.000 km², ~1 milhão de km lineares) entraram no GeoSGB [8].
- Antes, um usuário privado podia pagar até R$ 300 mil pelos dados. Desde agosto de 2024, o acesso é gratuito também para empresas [7].
- Há ainda as dez bases pontuais e poligonais do GeoSGB (AFLO, GEOCRON, GEODIV, GEOQ, LITO, PALEO, PETRO, PROJ, AERO, RECMIN) [21], a Plataforma de Dados Geoquímicos (2026) [22], o Atlas Geoquímico de MG (~10.000 amostras de 2009–2013, 178 mapas) [23] e o informe "Áreas Kimberlíticas e Diamantíferas de MG", com 775 corpos em MG e 976 contando GO e SP [24].

**Por que é pouco usado [inferência Itá, a partir de 6–24].** O volume de dado existe; o custo está em integrá-lo, por sete motivos concretos:

1. **Heterogeneidade instrumental e geométrica.** Na própria APIP, a Área 7 (GeoSGB 3069) tem linhas N–S a 400 m [10][12], a Área 1 COMIG tem linhas N30°W/N30°E a 250 m [15], e a Faixa Brasília Sul (3066) tem linhas N–S a 500 m [13]. Os sistemas gama também mudam de um levantamento para outro, e o canal eU é o que dá mais problema na sutura [14].
2. **Datums mistos.** A Faixa Brasília Sul foi processada em SAD-69, UTM MC 51°W [13]. Outros levantamentos estão em WGS-84 [14].
3. **Metadados contraditórios.** Para as linhas de controle da Área 7, uma tese da UFU dá 8 km e um resumo da SBGf dá 800 m [10][11]. Para o "Alto Paranaíba" (GeoSGB 1017), ano, espaçamento e altura não estão confirmados em fonte acessível [9].
4. **Acesso manual.** Arquivos grandes passam por um "Pedido de arquivo" com confirmação humana [9]. As URLs do RIGeo migraram entre três padrões, e o download automatizado falha com frequência (observação do inventário de dados da Itá, dez/2026).
5. **Formatos proprietários.** O GDB do Geosoft exige Oasis montaj, o *viewer* ou uma conversão [9].
6. **Geoquímica de épocas e laboratórios diferentes,** com limites de detecção variáveis e valores censurados ("<LD") [21].
7. **Conhecimento preso em PDF.** Exemplos: o relatório "Chaminés Alcalinas Oeste de Minas Gerais" (1978), especialmente relevante para a APIP e que precisa de OCR [9], teses da UnB/USP e relatórios finais de pesquisa. Não foi encontrado nenhum banco público digitalizado de furos (collar/survey/assay) para os complexos da APIP. Esses dados pertencem às operadoras (inventário de dados da Itá, dez/2026).

Cada um desses problemas tem solução conhecida. Juntos, custam meses de trabalho de geofísico sênior *por projeto*, e esse custo fixo explica por que júnior raramente faz a integração **[inferência Itá]**. O módulo Acervo foi desenhado para pagar esse custo uma vez, de forma sistemática e auditável, e reutilizá-lo em todos os alvos. Ele ainda não existe; a fase 1 do plano (seção 4.6) é a sua construção para a APIP.

---
## 3. Arquitetura Itá

A plataforma tem seis módulos, e cada um entrega ao seguinte um artefato versionado:

**Acervo** → cubo de dados harmonizado, com incerteza e linhagem
→ **Sistemas** → hipóteses geológicas e *proxies*
→ **Prospector** → mapas de favorabilidade com incerteza decomposta
→ **Ciclo** → próxima ação e regra de parada
→ **Campo** → nova observação, que volta ao Acervo.

**Território** é uma máscara e um custo aplicados em todas as etapas, e por isso aparece fora da cadeia linear.

O princípio de projeto é que **nenhum número entra no modelo sem procedência rastreável e sem uma estimativa da própria incerteza**.

### 3.1 Acervo — ingestão e harmonização

#### 3.1.1 Parsing de dados aerogeofísicos (XYZ e GDB)

**XYZ ASCII.** O XYZ Geosoft distribuído pelo SGB tem cabeçalho iniciado por `/` e blocos `Line Lxxxx` / `Tie Txxxx`. Os canais típicos são [9][13]:

- X e Y (UTM), latitude e longitude, `FIDUCIAL`;
- altura radar (`ALTURA`/`RALT`) e altitude barométrica ou GPS;
- `MAGBRUTO`, `MAGCOR`/`MAGNIV` (nivelado), `IGRF` e `MAGIGRF` (campo anômalo);
- canais gama (CT, K, eU, eTh), corrigidos e brutos;
- temperatura e pressão.

Os nomes mudam de projeto para projeto. Por isso, o *parser* da Itá não presume nomes de colunas. Ele:

1. lê o relatório final de cada levantamento;
2. monta um **dicionário de canais por projeto**, versionado e com campos `nome_original`, `nome_canônico`, `unidade`, `estado_de_processamento` e `fonte_no_relatório` (página);
3. **recusa ingerir** um canal sem mapeamento explícito.

Linhas e *tie-lines* são guardadas separadas, porque o nivelamento depende delas. Para o GDB, que é binário e orientado a linhas, o caminho documentado é exportar para XYZ ou CSV pelo *viewer* gratuito ou pelo Oasis montaj [9]. O método não depende de engenharia reversa do formato.

**Preservar o dado de linha.** Sempre que o XYZ existe, o trabalho é feito sobre ele, e não sobre os GeoTIFFs. O motivo: grids de 125 m [13][14] já embutem escolhas de interpolação e micronivelamento que o método quer controlar e propagar como incerteza.

#### 3.1.2 Campo de referência por época (DGRF definitivo)

Os levantamentos usados na APIP foram voados entre 2001 (Área 1 COMIG [15]) e 2005–06 (Faixa Brasília Sul, 3066 [13]; Área 7, 3069 [10][12]). O único levantamento de 2011 citado neste documento é a Área 14 Poços de Caldas (3082 [16]), fora da APIP. Os XYZ do SGB já trazem os canais `IGRF` e `MAGIGRF`, isto é, o campo de referência da data do voo já foi removido no processamento original [9][13]. Recalcular o campo de referência é, portanto, uma verificação de rotina, sem pretensão de diferencial, com dois usos concretos descritos abaixo.

A Itá calcula o IGRF-14 [108] com a biblioteca `ppigrf` 2.2.0, a 800 m de altitude elipsoidal. Para épocas até 2020 o IGRF-14 é definitivo (DGRF):

| Ponto (lat, lon) | Época | F (nT) | I (°) | D (°) |
|---|---|---|---|---|
| Araxá (−19,65; −46,94) | 2005,5 | 23.281 | −28,9 | −20,3 |
| Araxá | 2026,5 | 23.063 | −36,6 | −22,3 |
| Catalão I (−18,13; −47,80) | 2005,5 | 23.374 | −26,0 | −20,1 |
| Catalão I | 2026,5 | 23.145 | −34,0 | −22,1 |
| Pratinha I (−19,75; −46,17) | 2005,5 | 23.319 | −29,7 | −20,7 |
| Pratinha I | 2026,5 | 23.120 | −37,4 | −22,5 |
| Poços de Caldas (−21,85; −46,55) | 2011,5 | 23.065 | −33,9 | −20,9 |
| Poços de Caldas | 2026,5 | 22.906 | −39,3 | −22,2 |

A linha "Poços de Caldas 2011,5" corresponde ao 3082 (seção 5.1). Na APIP não há levantamento de 2011; a única época de 2011 na tabela é a de Poços de Caldas.

**[cálculo Itá]** Para conferir, os valores foram comparados com os campos de referência que Louro (2013) usou nas inversões de Catalão I (F = 23.402 nT, I = −25,9°, D = −20,1°) e de Serra Negra/Salitre (F = 23.370 nT, I = −27,9°, D = −20,5°) [41], e com o campo usado por Louro & Mantovani (2010) em Pratinha I (F = 23.270 nT, I = −29,71°, D = −20,51°) [42]. Os valores calculados para 2005,5 ficam a menos de ~50 nT e ~0,5° desses.

**Tamanho do efeito de uma época errada [cálculo Itá].** Com o mesmo `ppigrf`, a 0,8 km:

- um erro de 6 anos de época (2005,5 → 2011,5) muda F em −75 a −95 nT em toda a AOI (Araxá −83, Catalão I −90, Pratinha I −75, canto NW da AOI −95, Uberaba −93, canto SE −75 nT);
- a diferença real de época entre a Área 1 (2001) e o 3066/3069 (2005) é de ~4 anos, o que dá −68 a −82 nT na AOI.

Isso é um **deslocamento quase constante** de −75 a −95 nT, com variação de ~20 nT ao longo de ~300 km (gradiente da ordem de 1 nT a cada 15 km), uma ordem de grandeza abaixo de uma "tendência regional de centenas de nT". O deslocamento constante sai no passo 4 da sutura (regressão de offset, seção 3.1.4); o resíduo de gradiente é pequeno, mas sistemático ao longo da costura, e por isso entra no mapa de incerteza de sutura.

**Os dois usos que justificam a etapa:**

1. **DGRF definitivo no lugar do IGRF preditivo.** Um levantamento processado em 2005–06 removeu o campo de uma geração do IGRF em que 2005 ainda era época provisória e a variação secular era extrapolada. A diferença para o DGRF definitivo é tipicamente de poucos nT, podendo chegar a dezenas onde a extrapolação da variação secular errou mais. Essa diferença ainda não foi quantificada: ela depende da geração usada no processamento original, que será lida no relatório final de cada levantamento e recalculada ponto a ponto na fase 1. O efeito é pequeno diante de anomalias de centenas de nT, mas comparável às anomalias de intrusões pequenas (dezenas de nT, seção 3.3.1).
2. **Campo da época na modelagem direta e no MVI.** É aqui que a época pesa de verdade. Entre 2005 e 2026, a inclinação em Araxá muda ~7,7° e F cai ~220 nT. Uma inversão MVI, uma RTP ou o simulador do Ciclo que use o campo de hoje para dados de 2005 erra a direção do campo indutor em quase 8°, o que contamina a separação entre magnetização induzida e remanente. Qualquer modelagem direta usa o campo da época do voo.

**A latitude magnética é intermediária-baixa.** Pela relação dipolar tan I = 2 tan λₘ, I ≈ −29° (campo de 2005,5 na APIP) dá λₘ ≈ −15,5°. A redução ao polo funciona aqui, mas é sensível a erro de direção e é inválida na presença de remanência desconhecida (seção 3.3.1). Para visualizações e simulações, o campo indutor de referência da APIP é I ≈ −29°, D ≈ −20,5°, F ≈ 23.300 nT (época dos voos), e não o campo de 2026.

#### 3.1.3 SAD-69 → SIRGAS 2000

O IBGE define, na R.PR 01/2005, os parâmetros de translação SAD 69 → SIRGAS2000: ΔX = −67,35 m, ΔY = +3,88 m, ΔZ = −38,22 m. Esses parâmetros foram estimados a partir de 63 estações da rede GPS do Sistema Geodésico Brasileiro [106][107].

Isso só vale para coordenadas derivadas de técnica Doppler ou GPS. A rede SAD69 clássica tem distorções que uma translação constante não remove, e o IBGE as modela com grades NTv2 no ProGriD [107].

**Regra do Acervo.** Todo dado em SAD-69 recebe o atributo `realização` (clássica, SAD69/96 clássica ou Doppler/GPS). A transformação é escolhida conforme a realização: grade NTv2 para as clássicas, parâmetros da R.PR 01/2005 para Doppler/GPS. Se a realização não está documentada, o que é comum em relatórios antigos, o dado é transformado pelos dois caminhos e a diferença entra como incerteza posicional.

Na Faixa Brasília Sul (SAD-69, UTM MC 51°W [13]), um erro de datum de algumas dezenas de metros é irrelevante para anomalias de 4–6 km. Em compensação, é decisivo para cruzar com polígonos do SIGMINE, que são SIRGAS 2000 [132], e para posicionar trado a menos de 100 m de um alvo de drone.

#### 3.1.4 Nivelamento e sutura de grids

**Dentro de cada levantamento:**

- nivelamento por *tie-lines* nos cruzamentos;
- micronivelamento por filtragem direcional, no espírito de Minty (1991) [95]. A filtragem é feita *sobre o dado de linha* e o resíduo removido é guardado. A ideia é não apagar feições alongadas paralelas às linhas, como diques NW–SE do lineamento Az 125° [32], que na Área 7 não são paralelos às linhas N–S.

**Entre levantamentos, na APIP:**

- **Costura crítica:** a divisa GO–MG, perto do rio Paranaíba. A Faixa Brasília Sul (3066; 500 m N–S; 100 m; 2005) [13] encontra a Área 7 (3069; 400 m N–S; ~100 m; 2005–06) [10][12]. Catalão I e II ficam dentro do 3066. O limite sul do 3066 é 18°37'30"S [13], ~55 km ao sul de Catalão I **[cálculo Itá]**; a distância de Catalão até a faixa de sobreposição real com o 3069 depende do contorno dos dois levantamentos e será medida sobre os polígonos de voo na fase 1.
- **Procedimento:**
  1. reprojetar para o CRS do cubo;
  2. conferir o campo de referência removido no processamento original e, se for o caso, substituí-lo pelo DGRF definitivo da época própria (seção 3.1.2);
  3. continuar os dois levantamentos para a mesma altura nominal;
  4. estimar o deslocamento DC e o desvio de baixa frequência na faixa de sobreposição, por regressão robusta;
  5. fundir com peso cossenoidal na zona de transição.
- **Incerteza da costura:** a diferença entre os dois levantamentos na zona de sobreposição, depois do ajuste, é guardada como um mapa de **incerteza de sutura**. O Prospector recebe esse mapa como atributo, para não aprender "anomalias" que são artefato de borda.
- **Gama:** o mesmo procedimento vale para K, eTh e eU, com atenção especial ao eU [14]. Quando os volumes de cristal ou as calibrações diferem, o ajuste é feito por canal, sem forçar a razão eTh/K a casar.

#### 3.1.5 Geoquímica

Fontes: GEOQ, Plataforma Geoquímica e Atlas Geoquímico de MG [21][22][23].

**Harmonização:**

- **Lotes.** Cada amostra recebe `campanha`, `laboratório`, `método` e `LD`. O nivelamento entre lotes é feito por padrões e duplicatas quando existem, ou por quantis robustos em unidades geológicas comuns.
- **Censura.** Valores "<LD" são tratados como censurados, com imputação por máxima verossimilhança na geometria composicional. Nunca substituímos por LD/2 sem registro.
- **Transformação.** Antes de qualquer modelo, aplica-se transformação log-razão centrada (clr) ou isométrica (ilr) [97], porque concentrações são composições fechadas.
- **Bacia de captação.** Amostras de sedimento de corrente são associadas à sua bacia na BHO 2017 da ANA (1:50.000) [136]. O atributo é definido por bacia, não por ponto.

#### 3.1.6 Extração por LLM e visão de documentos do RIGeo

**Alvos de extração,** em ordem de valor e de facilidade:

1. tabelas de furos e amostras (coordenada, profundidade, teor);
2. parâmetros de levantamento (espaçamento, altura, sensores, datum);
3. descrições litológicas;
4. símbolos em mapas escaneados.

Essa ordem segue a evidência da competição USGS/DARPA *AI for Critical Mineral Assessment*. Lá, a extração com *prompt* teve F1 mediano de 0,77 para polígonos, 0,56 para polilinhas e apenas 0,35 para pontos, e o georreferenciamento automático de mapas chegou a RMSE mediano de 1,1 km [74]. **[inferência Itá]** Extrair furos de mapas escaneados é o gargalo. Por isso, texto e tabelas têm prioridade. A escala de ganho possível é grande: segundo a DARPA, os *hackathons* do CriticalMAAS reduziram uma avaliação típica de tipo de depósito de "dois anos" para "dois dias e meio" [75].

**Pipeline:**

- OCR mais modelo de visão-linguagem (VLM) com esquema JSON fechado por tipo de registro;
- cada valor extraído carrega `documento`, `página`, `bbox`, `trecho_literal`, `modelo`, `versão_do_prompt` e um **escore de confiança**;
- o escore é uma probabilidade calibrada, ajustada por regressão isotônica sobre uma amostra auditada por dupla digitação humana, estratificada por tipo de documento e por década. A confiança autodeclarada pelo modelo de linguagem é usada no máximo como atributo dessa calibração.

A BGS processou ~40.000 páginas de relatórios dos anos 1970–80 por duas vias (OCR com ontologia, e VLM sem OCR) e não publicou acurácia por falta de *ground truth* [76]. O protocolo da Itá prevê construir esse *ground truth* desde o primeiro lote. Meta de projeto: ≥ 500 registros auditados antes de usar qualquer valor extraído como rótulo.

**Regra.** Valor extraído por LLM entra no Prospector com peso igual à confiança calibrada e nunca como rótulo positivo sozinho. Rótulo positivo exige confirmação humana ligada à página de origem.

#### 3.1.7 Linhagem de dados

Cada célula do cubo e cada registro pontual tem um grafo de proveniência no modelo W3C PROV-O [109]: entidade (o dado), atividade (o processamento, com hash do código e dos parâmetros) e agente (pessoa ou modelo). Isso responde a três perguntas obrigatórias numa auditoria de geólogo:

1. *De onde veio este valor?*
2. *O que foi feito com ele?*
3. *O que muda no mapa final se este insumo estiver errado?*

A terceira se responde recomputando o mapa sem aquele insumo.

#### 3.1.8 O cubo

**Geometria:**

- CRS de trabalho na APIP: SIRGAS 2000 / UTM 23S (EPSG:31983).
- Célula-base regional de 100 m, ~1/4 do espaçamento de linha da Área 7.
- Células de 25 m em áreas de drone.

**Camadas e incerteza.** Cada camada tem `valor`, `incerteza` e `resolução_nativa`. A gravimetria pública é pontual e esparsa [19]. Ela é interpolada por krigagem com variância explícita, e a resolução nativa fica registrada (tipicamente quilômetros). Isso impede que o modelo trate um gradiente interpolado entre duas estações como feição real. A consequência para o operador anelar gravimétrico (seção 3.3.2) é forte: com estações regionais espaçadas de vários quilômetros, discos de 1–2 km não têm suporte na maior parte das células.

---

### 3.2 Sistemas — biblioteca de sistemas minerais

A biblioteca é escrita por geólogos e mantida em texto estruturado. Abordagens que geram camadas de evidência casando descrições de modelos de depósito com polígonos de mapas geológicos por *embeddings* (QueryPlot) são promissoras, mas o mesmo trabalho registra queda do AUPRC de validação de 47,31 para 43,52 ao somar a camada [71]. Por isso, esse tipo de camada entra como atributo candidato, nunca como substituto do modelo de sistema.

Cada sistema mineral é descrito em quatro componentes:

- **fonte**: de onde vêm o metal e o fluido;
- **via**: por onde migram;
- **armadilha**: onde precipitam ou se concentram;
- **modificador**: o que preserva, enriquece ou destrói.

Cada componente vira *proxies* mapeáveis, com a camada do Acervo correspondente e uma nota de confiança. A biblioteca cumpre dois papéis:

1. **Gera atributos** orientados por conhecimento para o Prospector.
2. **Fornece o *prior*** quando há poucos rótulos. Na APIP, há seis complexos carbonatíticos mineralizados conhecidos, que formam só quatro grupos espacialmente independentes (seção 3.3.6), um número pequeno demais para aprendizado puramente orientado por dados (seção 3.3.4).

#### 3.2.1 Carbonatito Nb–ETR–P (APIP)

**Contexto.**

- **Geometria.** A APIP é um cinturão NW–SE de ~400 × 150 km na borda SW do Cráton do São Francisco, sobre o Alto do Paranaíba [40]. As intrusões aparecem alinhadas por mais de 1.000 km segundo NW–SE [32].
- **Idades.** O magmatismo alcalino-carbonatítico principal é do Cretáceo Superior: a maioria das idades compiladas no inventário da Itá para os complexos fica entre ~83 e ~87 Ma (Serra Negra ~85 Ma [31]), com o intervalo total indo de ~77 a ~97 Ma (Araxá), e os kamafugitos do Grupo Mata da Corda têm 85–75 Ma [40]. Idades de até ~120 Ma (Cretáceo Inferior, Aptiano) aparecem na literatura da província para algumas intrusões kimberlíticas mais antigas, e não para os complexos carbonatíticos (fonte primária a citar nominalmente antes da publicação).
- **Complexos.** Catalão I (~27 km²), Catalão II (~14 km²), Araxá, Tapira (~35 km²), Serra Negra (~65 km²) e Salitre I–III [31][32][41].

**Mineralogia econômica:**

- **Pirocloro.** Na rocha fresca de Catalão I dominam natro- e calciopirocloro. No minério residual, o kenopirocloro rico em Ba [34].
- **ETR.** Monazita [33], fosfatos secundários do grupo da crandallita (florencita, com ~32% de óxidos de ETR segundo a lista citada pelo SGB [55], e gorceixita, sem dado quantitativo nas fontes lidas) e bastnasita nos sistemas carbonatíticos em geral [47].
- **Fosfato.** Apatita.

**Componentes do sistema:**

| Componente | Descrição | Evidência |
|---|---|---|
| Fonte | Fusão mantélica alcalina ultrapotássica; os complexos reúnem bebedouritos, foscoritos, nelsonitos, carbonatitos e kamafugitos | [31] |
| Via | Zonas de fraqueza litosférica (lineamento Az 125°); câmaras crustais profundas a ~6 km (Catalão II) e duas câmaras interligadas a ~10 km (Serra Negra–Salitre) | [32][10][43][44] |
| Armadilha | ETR em fases carbonatíticas tardias (grupos C3 com até ~13% BaO e ~5% SrO; C4 com até ~2,5% REE₂O₃); Nb em nelsonitos P2/P3 (Catalão I) e N1 (Catalão II); halo de fenito de ~5 km² | [31][33][35][47] |
| Modificador | Intemperismo: manto (regolito) de até ~250 m em Catalão I; em Araxá, o P₂O₅ cai em direção à rocha fresca, mas a espessura do manto não foi extraída da tese de Grasso [37]; ~80 m em Catalão II, com envelope de Nb de ~70 m; 120 m intemperizados no Araxá–St George. O supergênico em Catalão II tem 1,69% contra 1,48% Nb₂O₅ na rocha fresca | [35][38] |

**Proxies mapeáveis:**

| Proxy | Camada (Acervo) | Escala | Sinal esperado | Confiança / ressalva |
|---|---|---|---|---|
| Anomalia magnética circular ou anelar | Área 7 / 3066 → ASA, NSS, tilt sobre a ASA, MVI | 1–10 km | Alta amplitude de ASA/NSS; anel | Alta para os complexos grandes (centenas a milhares de nT). A direção de magnetização não é previsível de um complexo para outro (Tapira +65,9°/169,5°; Salitre I-NW +48,3°/−155,4°) [41]; ver 3.3.1 |
| Alto gravimétrico com baixo local interno | Estações SGB + IBGE; IAG e levantamentos de detalhe só sobre complexos conhecidos | 2–10 km | Δg residual central < anel | Cordani et al. (2025, resumo expandido) relatam o baixo em todos os complexos conhecidos estudados, exceto Araxá [45]. Amostra selecionada; o regolito espesso pode produzir o baixo sozinho (3.3.2). Cobertura pública insuficiente para r ≤ 2 km: fora dos experimentos retrospectivos |
| eTh alto, eTh/eU alto, K baixo | Gama 3069/3066 | 0,5–5 km | eTh > 100 ppm (análogo Ponta Grossa) | Média. No Arco de Ponta Grossa, no perfil de Barra do Itapirapuã, não houve correlação entre as mineralizações de Fe e ETR e as respostas radiométrica e magnética [46] |
| Domo topográfico, drenagem radial | Copernicus GLO-30 | 2–10 km | Estrutura circular | Média. Serra Negra é um domo pronunciado; outras intrusões não |
| Ba, Sr, ETRL, Nb, P em sedimento ou solo | GEOQ / Atlas MG, por bacia | Bacia | Anomalia clr positiva | Média. Densidade amostral baixa [23] |
| Profundidade de regolito | MDE + pedologia + HVSR (campo) | Local | Perfil espesso | Com 80–250 m de perfil [35], o regolito concentra o minério residual e, ao mesmo tempo, filtra o sinal de superfície (gama, geoquímica) e o gravimétrico |

**Análogo de descoberta sob cobertura.** Mount Weld (Austrália) foi descoberto em 1966 por uma anomalia aeromagnética circular pronunciada sob cobertura, com regolito de mais de 120 m [48] (fonte secundária). É o análogo direto do problema da APIP.

**Taxa-base.**

- O carbonatito médio aflora em ~3 km² (de 0,01 a 78,5 km² em 27 complexos); somando fenito e rochas associadas, o alvo chega a ~10 km² [47].
- Dos carbonatitos catalogados (base de Woolley & Kjarsgaard, 2008, citada por Simandl), ~6% têm mina ativa, ~3% mina histórica e ~11% recurso estabelecido [47]. Simandl converte isso em "9 em 100" de probabilidade de um carbonatito recém-descoberto hospedar mina [47].

**Como o número é usado.** "~9% dos carbonatitos catalogados têm ou tiveram mina" é uma frequência numa população que já passou por filtro de descoberta: os catalogados são, em média, mais aflorantes, maiores e mais estudados que os ainda não achados. A frequência não é, portanto, a probabilidade de uma intrusão cega nova. O método usa 9% como *prior* inicial do Ciclo para o nó "carbonatito → depósito econômico", com a hipótese explícita de que ele provavelmente **superestima** a taxa para intrusões cegas, e com análise de sensibilidade a valores menores (por exemplo, 2–5%, valores de cenário, não estimativas).

Na APIP, a frequência local é ainda mais alta: **5 dos 6 complexos têm mina** de Nb ou P. Araxá, Catalão I, Catalão II e Tapira [5][36][149], e Salitre, onde a EuroChem inaugurou o Complexo Serra do Salitre (fosfato e fertilizantes) em março de 2024 [156]. Só Serra Negra não tem mina. Em grupos independentes (seção 3.3.6), os quatro grupos têm mina. Uma taxa local tão alta é o retrato do viés de descoberta (os aflorantes e mais ricos foram achados e desenvolvidos primeiro) e não vale para intrusões cegas.

#### 3.2.2 ETR–Ti sedimentar derivado de kamafugito (tipo Tiros)

**Por que é um sistema separado.** Ele tem fonte magmática comum com os complexos (o magmatismo do Cretáceo Superior, ~90–75 Ma), mas a armadilha é sedimentar-supergênica. Misturar os dois num rótulo único ensina o modelo a procurar *bullseyes* magnéticos onde o alvo é um pacote estratiforme.

**O depósito de referência (Tiros, Resouro).**

- MRE (jul/2024): 1,7 bilhão de t @ 12% TiO₂ e 3.900 ppm TREO, com fatia de alto teor de 120 Mt @ 23% TiO₂ e 9.000 ppm TREO [39].
- ⚠ A ANM (2026) dá 1,4 bilhão de t M&I @ 4.000 ppm TREO e 0,5 bilhão de t inferidas @ 3.700 ppm, o que corresponde a uma atualização posterior ao MRE de 2024 [3].

**Componentes:**

| Componente | Descrição | Proxy |
|---|---|---|
| Fonte | Fluxos e piroclásticas kamafugíticas da Formação Patos (Grupo Mata da Corda) | Polígonos LITO do Grupo Mata da Corda; magnetismo de alta frequência ("extremamente magnético" [40]) |
| Via | Erosão e retrabalhamento sedimentar | Paleodrenagens; geometria de chapadas no MDE |
| Armadilha | Arenitos e conglomerados da Formação Capacete; perovskita alterada a anatásio | Topos aplainados; espessura da Capacete (> 60 m) [39] |
| Modificador | Oxidação intensa (~50 m SOX e ~10 m MOX); a camada de alto teor tem 2–10 m e aflora com frequência; alto teor ligado a Fe alto e SiO₂ baixo [39] | Óxidos de Fe³⁺ (Sentinel-2) em solo exposto; geoquímica Fe/Si |

**Ressalva.** A ligação dos ETR com argila iônica em Tiros é "suspeita, mas não confirmada" [39]. Esse sistema não é tratado como IAC enquanto não houver teste de lixiviação.

#### 3.2.3 ETR em argila de adsorção iônica (IAC)

**Mecanismo.** Por EXAFS, a maior parte do REE³⁺ está como complexos de esfera externa hidratados sobre caulinita. A coordenação é de 7,9–8,3 ± 0,9 O por Y a 2,35–2,38 Å, e não há Al ou Si a menos de 4 Å [49]. Por isso o ETR é trocável por cátion, e o teste diagnóstico é de troca iônica.

**Protocolo de referência:** 1 g de amostra em 40 mL de (NH₄)₂SO₄ 0,5 M a pH 4, agitado por 1 h [49]. Valores obtidos com ele:

- China LJ316: 1.000,9 mg/kg trocáveis, 37% ETRP;
- Madagascar PIT2: 1.963 ppm [49];
- Caldeira (ANSTO, AMSUL a pH 4,0, 48 compósitos com TREO > 4.000 ppm): Nd 74%, Pr 71%, Tb 57%, Dy 56% [50].

**Componentes:**

| Componente | Descrição | Proxy |
|---|---|---|
| Fonte | Granitos tipo A, sienitos e complexos alcalinos com ETR em minerais lixiviáveis; zircão e zirconolita refratários inibem ETRP [49] | LITO; eTh e eU altos na rocha-mãe |
| Via | Soluções de intemperismo; águas intersticiais com pH 6,98–8 e baixa força iônica (Madagascar) [49] | Clima e pedologia (BDiA [143]) |
| Armadilha | Saprolito caulinítico/haloisítico; em Serra Verde, perfil laterítico de 30–35 m com ~6 m de saprolito argiloso mineralizado [54] | HVSR (espessura); MDE (platôs, encostas suaves) |
| Modificador | Erosão (destrói); preservação geomórfica | Índice de intemperismo gama + MDE (Wilford 2012 [96]); K/Th baixo |

**Regra de dados.** O esquema do banco da Itá separa "TREO total" e "TREO trocável" em colunas distintas. TREO total sem teste de lixiviação **não** caracteriza IAC.

#### 3.2.4 Ferro em BIF (Quadrilátero Ferrífero)

| Componente | Descrição | Proxy |
|---|---|---|
| Fonte | Formação Cauê (Grupo Itabira), ~200–300 m [58] (⚠ a IUGS dá até 350 m [59]); deposição em 2.520–2.420 Ma [58], ou seja, na passagem Neoarqueano–Paleoproterozoico (o limite é 2.500 Ma) | Polígonos LITO; mag |
| Via | Fluidos transamazônicos (~2,1–2,0 Ga) por zonas de cisalhamento; possível evento de 1,8 Ga [58] | Lineamentos; domínio de alta deformação a leste |
| Armadilha | O itabirito dolomítico é mais favorável que o silicoso; em Águas Claras, o minério friável foi > 85% do lavrado [60] | Mapear o protominério de transição Cauê/Gandarela |
| Modificador | Supergênese hematítica; carste no itabirito dolomítico; MnO como penalidade [58][60] | Gravimetria e gradiometria (contraste ~0,5 g/cm³ [61]) |

Minério de alto teor: Fe > 64%, quase sem SiO₂, Al₂O₃, P e álcalis [58][60].

#### 3.2.5 Li em pegmatito LCT (Araçuaí–Jequitinhonha)

| Componente | Descrição | Proxy |
|---|---|---|
| Fonte | Granitos cambrianos de duas micas pós-colisionais com cúpulas pegmatoides; cassiterita U–Pb de 512,39 ± 6,38 e 506,68 ± 7,30 Ma [65] | LITO; gama (K, eTh/eU) |
| Via | Migração de fundido residual; os corpos mais enriquecidos são os **mais distais** do granito [64] | Distância ao granito como atributo **não monotônico** |
| Armadilha | Estruturas dilatacionais em xistos; corpo de ~800 m × 40 m com 20–30% de espodumênio a ~3 km do plúton [65] | Lineamentos; mica branca (Al-OH ~2190 nm) [129] |
| Modificador | Intemperismo (caulinização); sinal aéreo fraco | Halos de Li–Cs; Rb/K em feldspato; Li em mica [64]; LIBS para Li no campo |

---
### 3.3 Prospector — atributos, aprendizado e validação

#### 3.3.1 Atributos magnéticos em latitude magnética baixa e com remanência

**O problema.** Na APIP, o campo indutor tem I ≈ −25° a −31° na época dos voos (2005,5) e −33° a −38° hoje, conforme o ponto da AOI (tabela 3.1.2 e cálculo Itá nos cantos da AOI). Remanência relevante é frequente, mas não universal:

- **Tapira** tem direção de magnetização total estimada em I = +65,9°, D = 169,5° por Louro (2013), com o método MinMax de RTP iterativa (Fedi et al., 1994 [152], na implementação de Cordani & Shukowsky, 2009, citada em [41]). Essa direção tem polaridade invertida e fica a **~143°** do campo indutor de 2005 (I −29°, D −20,5°) **[cálculo Itá]**, longe de "quase oposta" (180°). A RTP aqui é a ferramenta de busca da direção; ela não "fornece" a magnetização.
- **Salitre I** tem dois corpos com magnetizações em hemisférios opostos: NW com +48,3°/−155,4° (a ~141° do campo indutor **[cálculo Itá]**) e SE com −30,4°/−18,7°, próxima do campo indutor [41].
- **Pratinha I** tem Q ≈ 0,53 segundo Louro (2013), ou seja, a componente induzida é ~2× a remanente [41]. É um caso de **Q < 1**: a remanência existe, mas não domina. ⚠ A direção de magnetização total de Pratinha I diverge entre as fontes (ver 4.3).
- **Catalão II** tem remanência "significativa", mas foi modelado como induzido [43].

**[inferência Itá]** Uma magnetização total de inclinação positiva num campo indutor de inclinação negativa inverte a polaridade da anomalia: o "alto" vira "baixo". Um classificador treinado em TMI ou RTP aprende uma forma de anomalia que não se repete de um complexo para outro.

**Decisão de projeto.** Os atributos magnéticos do Prospector são escolhidos por serem **pouco sensíveis** à direção de magnetização; nenhum deles é estritamente independente dela, e o resíduo de dependência é medido no experimento E4 (seção 4.4). A tilt calculada sobre o campo total depende da direção e fica fora dessa lista. O Prospector usa:

1. **Amplitude do sinal analítico (ASA) 3D,** |A| = √(Tₓ² + T_y² + T_z²) [89]. Ressalva: em 3D, a ASA não é estritamente independente da direção de magnetização [90]. É bem menos sensível a ela que o RTP, e é por isso que foi escolhida.
2. **Intensidade normalizada da fonte (NSS),** calculada a partir dos autovalores do tensor de gradiente magnético estimado do TMI. Pilkington & Beiki (2013) a propuseram justamente para mitigar o efeito da remanência, por ser menos sensível à direção de magnetização que a ASA [151]. A NSS entra ao lado da ASA, e o E4 compara as duas.
3. **Derivada tilt calculada sobre a ASA ou sobre a NSS,** θ = atan(∂|A|/∂z / |∇ₕ|A||) [91], e sua derivada horizontal total. A tilt calculada sobre o TMI ou o RTP **depende fortemente** da direção de magnetização: com remanência invertida, borda e centro trocam de lugar. Por isso a tilt sobre TMI/RTP só aparece no E4, como atributo de contraste. Sobre a ASA ou a NSS, a tilt equaliza fontes de amplitude diferente, o que é útil para intrusões pequenas (dezenas de nT, como os corpos máficos Estrela do Sul–Grupiara: CMA de −19,9 a +51,9 nT [10]) ao lado de complexos de centenas a milhares de nT.
4. **Inversão do vetor de magnetização (MVI)** [94], ou inversão de amplitude, com o campo indutor da *época do voo*. O atributo é o módulo |M| e a sua incerteza, nunca a susceptibilidade de uma inversão clássica "só induzida" [93]. O ponto de partida são os contrastes publicados: 0,15–0,21 SI em Catalão I e 0,10–0,20 SI em Serra Negra/Salitre [41]. Também se usa a transformação ASVI/Ba para obter um modelo preliminar rápido sob remanência [44]. Louro (2013) mostrou que um modelo inicial reduz o tempo de inversão em 74,89% [41].
5. **Deconvolução de Euler** [92] para estimar profundidade de fonte, com índice estrutural 2–3 para corpos compactos ou cilíndricos e 1 para diques e bordas de bloco (o Atlas usa N = 2 por padrão, com N selecionável; o autoteste usa N = 1 porque mede o topo de um prisma pelas bordas), usada como atributo com dispersão. A Euler também é afetada por fontes com remanência, embora menos que a RTP; por isso as soluções são filtradas por índice estrutural e comparadas com as de inversão. O caso de Pratinha I mostra a dispersão: a profundidade do topo é de ~200 m por Euler, ~400–800 m por inversão e ~1.000 m por EHD-Depth (Louro, 2013 [41]); Louro & Mantovani (2010) obtêm ~1.500 m (inversão do campo reduzido por Baranov), 1.700–2.000 m (grupo 1, direção de Fedi) e 2.500–2.700 m (grupo 2, ASVI e amplitude) [42]. A dispersão entre métodos entra como atributo de incerteza.
6. **Textura de alta frequência:** energia em banda de 0,5–2 km. Ela separa o ruído do vulcanismo Mata da Corda ("extremamente magnético" [40]) de cúpulas intrusivas.

#### 3.3.2 Gama, gravimetria, geoquímica, relevo e espectral

**Gama.**

- Canais: K (%), eTh (ppm), eU (ppm) e contagem total.
- Razões eTh/K, eU/eTh, eTh/eU e o parâmetro F = K·eU/eTh.
- Índice de intensidade de intemperismo por regressão gama + MDE (Wilford 2012 [96]).

O sinal gama vem dos ~20–30 cm superficiais [129]. **Sob 80–250 m de manto de intemperismo (regolito), ele mede o topo do perfil.** Como monazita e pirocloro residuais estão no regolito, o sinal ainda carrega informação sobre o alvo, mas o atributo deve ser lido como "química do topo do perfil", e não como química do protólito.

Referências: assinatura de carbonatito na Ponta Grossa com eTh > 100 ppm, eTh/eU alto e K baixo [46]; Fazenda Buriti (GO), onde a lógica booleana sobre eU, eTh e U/Th gerou os alvos de ETR e a magnetometria mapeou bem os máficos [128].

**Gravimetria: o vetor "baixo dentro do alto".** Cordani et al. (2025), num resumo expandido do 19º CISBGf, relatam que as anomalias gravimétricas locais *baixas* dentro das positivas que estudaram estão associadas a carbonatitos e que todos os complexos considerados, exceto Araxá, têm esse baixo [45]. Os carbonatitos são menos densos que os ultramáficos e foscoritos encaixantes, e é neles que estão P, Nb e ETR [45]. Duas ressalvas limitam o alcance do resultado: (i) é um resumo de congresso, sem a revisão de um artigo; (ii) o "todos" se refere a complexos já conhecidos, uma amostra selecionada, e não diz com que frequência um baixo local dentro de um alto aparece *sem* carbonatito. A hipótese é operacionalizada com um **operador anelar**:

> C(r) = ḡ_res(disco de raio r) − ḡ_res(anel de r a 2r), para r ∈ {1, 2, 4} km,

calculado sobre a Bouguer residual. A residual é obtida por continuação ascendente, nos mesmos parâmetros que Zanon dos Santos et al. usaram para o regional (15.000 m na área total e 5.000 m no complexo) [43].

**Limite de densidade de dado.** Com só as estações regionais do SGB e do IBGE, de espaçamento típico de vários quilômetros, um disco de 1–2 km e um anel de 2–4 km não têm suporte em quase nenhuma célula da AOI. A contagem de estações por célula de 10 km na AOI será publicada com o protocolo (fase 0), mas a expectativa é que só r = 4 km seja calculável em parte da área. Por isso:

- **o operador anelar não entra em E1–E9** (seção 4.4). Os experimentos retrospectivos usam só a Bouguer regional krigada, com a sua variância, como atributo de baixa resolução;
- C(r) entra **só na fase prospectiva**, sobre levantamento gravimétrico terrestre próprio, desenhado para o raio de interesse.
**Confusão com o regolito.** Um manto de intemperismo (regolito) de 80–250 m [35] tem porosidade alta e densidade aparente baixa e, por si só, produz um baixo gravimétrico local sobre o complexo. O "baixo dentro do alto" pode, portanto, ser regolito, e não carbonatito. No modelo direto do Ciclo e na interpretação de C(r), a espessura e a densidade do regolito entram como parâmetros de incômodo (*nuisance*), com *prior* informado por MDE, pedologia e, no campo, HVSR e trado. Um baixo só conta como evidência de carbonatito depois de descontado o efeito do regolito estimado.

**Araxá, a exceção.** Atribuir o caso ao manto espesso e rico em óxidos e fosfatos, como compensação do déficit de densidade, contraria a física do parágrafo anterior: o regolito poroso tende a *reforçar* o baixo, não a apagá-lo. Ficam mantidas duas hipóteses alternativas, ambas **[inferência Itá]** a testar:

1. o núcleo do Barreiro é dominado por foscorito, glimmerito ou carbonatito em *stockwork* misturado com rocha densa, sem um corpo carbonatítico central contínuo de baixa densidade;
2. a geometria e a densidade de estações do levantamento usado não resolvem um baixo de pequeno diâmetro sobreposto ao alto do complexo.

**Geoquímica.**

- clr ou ilr [97] e fatores robustos.
- Anomalia por bacia de captação, normalizada pela área a montante.
- Elementos-chave: Nb, La, Ce, Nd, P, Ba, Sr, Th.
- O horizonte do perfil é covariável sempre que conhecido.

**Relevo (Copernicus GLO-30, 30 m).**

- Curvaturas, rugosidade, TWI e MrVBF [98] (planura de vale e de topo, proxy de preservação de regolito).
- Detecção de estruturas circulares (transformada de Hough sobre bordas) e de drenagem radial.
- Ressalva: o GLO-30 é um **MDS** e inclui dossel. Eucalipto e mata deformam a morfometria [104]. O dossel é mascarado com MapBiomas Coleção 10 [105].

**Espectral, com ressalvas do Cerrado.**

- **Sentinel-2.** Índices de Fe³⁺ e de argila/carbonato (B11/B12). O ajuste parabólico B6–B8A–B9 para a feição de 0,9 µm limita a saída a 60 m e funciona pior para goethita e hematita [101].
- **ASTER SWIR.** Só o arquivo 2000–2008, porque o SWIR ficou inutilizável a partir de 23/04/2008 [102].
- **EnMAP.** Mapeou Nd em 740 e 800 nm em Mountain Pass, mas a detecção ficou restrita a alvos expostos em clima árido ou semiárido [100].
- **Feições de Nd.** As feições de ~740 e ~800 nm (744 e 802 nm nos espectros de laboratório) aparecem com ~1.000 ppm Nd e exigem SNR > ~250:1 segundo Neave et al. (2016) [99]; para profundidade de banda de 0,02 detectada a 3σ, a exigência é SNR ≥ ~150 com pixel puro e ~300 com metade do pixel coberto **[cálculo Itá]**.
- **PRISMA.** Uso comercial restrito a grupo com usuário principal sediado na Itália [103].

**Decisão.** Na APIP, com latossolo espesso, Cerrado e agricultura, a detecção direta de ETR por satélite é **hipótese não demonstrada**. O espectral entra como atributo de solo exposto e óxidos de Fe, em imagens da estação seca, mascaradas por uso do solo. O *peso* dele é aprendido e reportado, não assumido.

#### 3.3.3 Formulação de aprendizado: positivo-não-rotulado

Prospecção é um problema PU: área sem depósito conhecido é "não explorada", não "estéril". Os classificadores PU partem da hipótese SCAR (*selected completely at random*): os positivos rotulados seriam uma amostra aleatória de todos os positivos [81][83].

Na APIP, essa hipótese é **falsa**. Os complexos conhecidos foram achados porque afloram, formam domos ou estão perto de estradas e cidades. Pratinha I, sem afloramento, não é um positivo rotulado [42]. Por isso, o Prospector:

1. **Modela a propensão de rotulagem** e (π) por meio de covariáveis de "esforço exploratório", no enquadramento SAR (*selected at random given attributes*) [83][154]. O cuidado central é a **ordem temporal**: as covariáveis precisam descrever o esforço *antes* da descoberta de cada complexo. Estradas, cidades e processos minerários atuais ao redor de Araxá, Tapira e Catalão são, em grande parte, **consequência** das minas, e um modelo de propensão feito com elas reencontraria os complexos por causalidade reversa. Por isso:
   - **malha viária e núcleos urbanos históricos:** digitalizados das primeiras edições das cartas topográficas do IBGE em 1:250.000 ou 1:100.000 (décadas de 1950–70), e não da malha atual;
   - **processos minerários datados:** só processos DNPM com protocolo anterior à data de descoberta (ou de primeiro registro na literatura) de cada complexo. O número do processo traz o ano (formato número/ano), e o join com o Cadastro Mineiro é feito por número e ano (seção 3.6.1). Limitação: processos antigos arquivados podem faltar na base atual, o que é um viés de sobrevivência e fica registrado;
   - **data de descoberta de cada complexo:** levantada na literatura com fonte (por exemplo, no relatório "Chaminés Alcalinas Oeste de Minas Gerais", 1978 [9]); onde não houver data com fonte, o complexo é marcado e a análise é repetida sem ele;
   - **ajuste com exclusão:** a propensão é ajustada excluindo *buffers* ao redor dos complexos (o mesmo *buffer* do LOGO, seção 3.3.6), para que o modelo de esforço não aprenda os próprios rótulos;
   - **covariáveis confundidas com a geologia** ficam fora da propensão e são testadas à parte. A densidade de afloramentos no AFLO é o caso principal: domos de intrusão afloram mais, então ela mede geologia tanto quanto esforço. Cobertura por levantamento detalhado também fica fora, porque esses levantamentos foram feitos *depois* e *por causa* das descobertas.

   Distância a estradas atuais, densidade não datada de processos no SIGMINE e densidade de afloramentos ficam fora da propensão histórica: com elas, o teste E7 falharia por construção (seção 4.4).
2. **Faz PU-bagging** [82] com GBM e RF, abordagem já aplicada em 3D com RF e XGBoost [69]. A cada *bag*, um subconjunto dos não rotulados serve de pseudo-negativo, excluindo os 5–10% mais parecidos com os positivos, como no GFM4MPM [70]. A lista de exclusão é refinada por anotação recursiva. Na literatura, o ótimo foi de duas iterações, com ganho de desempenho < 6% [68].
3. **Evita vazamento por densidade de dado.** Gravimetria terrestre densa (as 348 estações IAG em Serra Negra/Salitre [12]) e magnetometria terrestre existem *só* sobre alvos conhecidos. Se essas camadas entrarem, o modelo aprende "onde há dado detalhado, há complexo". No experimento retrospectivo, **só entram camadas de cobertura homogênea** (aerolevantamentos regionais, gravimetria SGB e IBGE, GEOQ, MDE, satélite). Dados detalhados entram só na fase prospectiva, com uma *flag* de cobertura.

#### 3.3.4 Hierarquia de rótulos e o problema dos seis positivos (quatro grupos)

Seis complexos mineralizados, que na prática são quatro grupos espacialmente independentes (seção 3.3.6), não treinam um GBM. Por isso, decompomos o alvo em uma cadeia de tarefas:

| Tarefa | Rótulos | N aproximado | Papel |
|---|---|---|---|
| T1 — "intrusão alcalina/ultramáfica presente" | 775 corpos kimberlíticos/kamafugíticos em MG [24] + complexos + Ferragem 7, 8, 10, 11, 19 [10] | Centenas | Aprendizado orientado por dados de assinaturas de intrusão. É aqui que a ASA é fraca (corpos de dezenas de nT) e que o teste do modelo contra o *baseline* é mais informativo |
| T2 — "complexo carbonatítico" | Catalão I, Catalão II, Araxá, Tapira, Serra Negra, Salitre (I–III como grupo) | 6 complexos, **4 grupos independentes** | Cabeça de baixo N, regularizada pelo *prior* do Sistemas (3.2.1) |
| T3 — "mineralização Nb/ETR/P no regolito" | Os mesmos, com mina ou recurso | 5 complexos com mina (só Serra Negra sem mina); 4 de 4 grupos | Não é aprendida; vem do *prior* de Simandl [47] condicionado a T2, com a ressalva de 3.2.1 |

A heterogeneidade da classificação litológica no informe dos 775 corpos [24] é tratada como ruído de rótulo, com peso por confiança.

**Por que o modelo é híbrido.** A combinação de favorabilidade por conhecimento (Sistemas) com verossimilhança orientada por dados (T1) é uma escolha deliberada. A evidência mais próxima vem de outro sistema mineral: em cobre pórfiro na Cordilheira Americana, Alfonso et al. (2024) obtiveram métricas "relativamente pobres" para os dados sul-americanos e resultados significativamente diferentes entre modelos treinados na América do Norte e na América do Sul, e recomendam cautela ao aplicar o método PU a áreas novas [67]. **[inferência Itá]** Espera-se o mesmo para carbonatitos, mas não se conhece estudo publicado que o demonstre para esse sistema. Por isso a Itá não transfere modelos de carbonatitos de outras províncias sem recalibrar na APIP.

#### 3.3.5 Arquiteturas

- **Baselines obrigatórios:** ranqueamento por um único atributo (ASA; NSS; eTh; Bouguer regional krigada) e pesos de evidência. O operador anelar sai da lista de *baselines* retrospectivos pelo motivo da seção 3.3.2. Lawley et al. (2022) registraram AUC de 0,787 e 0,870 com pesos de evidência contra 0,983 e 0,991 com GBM em teste espacialmente independente [66]. É essa distância que a Itá quer medir no caso da APIP, com uma diferença importante: lá o alvo era continental e com muitos rótulos; aqui, para T2, o *baseline* ASA pode já estar perto do teto (seção 4.4), e a comparação informativa é a de T1.
- **GBM e RF com PU-bagging** sobre atributos tabulares multiescala, com estatísticas em janelas de 0,5, 2 e 8 km.
- **CNN sobre janelas multicanal** de 64 × 64 células (6,4 km a 100 m, a escala de um complexo com halo), com aumento de dados por rotação e reflexão. Isso é defensável porque as anomalias não têm orientação fixa sob remanência.
- **Atributos de modelo de fundação autossupervisionado.** Pré-treinamento por *masked image modeling* sobre o cubo inteiro, sem rótulos, como no GFM4MPM [70], com os *embeddings* alimentando o GBM. Os ganhos foram relatados por Daruna et al., mas o resumo lido não dá números de AUC ou F1 [70]. O ganho é tratado como hipótese a medir no dado da Itá.

#### 3.3.6 Validação espacial

**Por que "por complexo" não basta: os grupos independentes.** **[cálculo Itá]** Distâncias geodésicas entre centros, a partir das coordenadas aproximadas do inventário da Itá (a recalcular sobre os polígonos LITO antes do congelamento):

| Par | Distância entre centros |
|---|---|
| Salitre I – Salitre II | 9,0 km |
| Catalão I – Catalão II | 11,6 km |
| Serra Negra – Salitre II | 12,2 km |
| Salitre I – Salitre III | 13,0 km |
| Serra Negra – Salitre I | 16,8 km |
| Salitre II – Salitre III | 18,2 km |
| Araxá – Tapira | 27,0 km |
| Salitre III – Araxá (menor distância entre o grupo Serra Negra–Salitre e Araxá) | 62,0 km |
| Serra Negra – Catalão I (menor distância entre os grupos de Catalão e de Serra Negra–Salitre) | 133,7 km |

Com um *buffer* de 15 km, retirar Catalão I retira também Catalão II, e retirar Serra Negra retira os Salitres. Além disso, a seção 3.2.1 (componente "Via") descreve Serra Negra–Salitre como duas câmaras interligadas a ~10 km de profundidade. Os seis complexos (oito corpos, com Salitre I–III contados como um complexo) não são seis *folds* independentes; eles formam **quatro grupos**:

- **G1** = {Catalão I, Catalão II};
- **G2** = {Serra Negra, Salitre I, Salitre II, Salitre III};
- **G3** = {Araxá};
- **G4** = {Tapira}.

**Regra de agrupamento (pré-registrada).** Dois complexos ficam no mesmo grupo quando a distância entre as bordas dos seus polígonos é menor que o *buffer* b, por ligação simples (se A liga a B e B liga a C, os três ficam juntos). Com b = 15 km, os quatro grupos acima resultam das distâncias da tabela. Araxá e Tapira estão a 27 km entre centros, e a ~21 km entre bordas com os raios aproximados do inventário: ficam separados com b = 15 km. Se o variograma dos resíduos, calculado antes do congelamento, exigir b > ~21 km, Araxá e Tapira se fundem num grupo só, **N passa a 3** e todos os critérios "≥ 3 de 4" da seção 4.4 passam a "3 de 3". Essa regra fica escrita antes de olhar o variograma.

- **Leave-one-group-out (LOGO).** Cada grupo G1–G4 é retirado inteiro, com *buffer* de b = 15 km medido a partir da borda do polígono de cada complexo do grupo, e o modelo é treinado no resto. **N = 4 unidades de teste independentes para T2.** Neste documento, LOCO significa sempre "por grupo".
- **CV em blocos** com lado maior que o alcance do variograma dos resíduos. O variograma é calculado antes, e o tamanho mínimo pré-registrado é de 25 km, maior que o diâmetro de Serra Negra mais o halo. Os blocos são atribuídos aos *folds* de modo que nenhum grupo G1–G4 seja dividido entre treino e teste. Usa-se zona de exclusão (*buffer*) entre treino e teste [84][85]. Para T2, a CV em blocos não cria unidades independentes além das quatro; ela serve sobretudo para T1.
- **Ressalva metodológica.** De Bruin et al. (2022) mostraram que a CV em blocos é pessimista em amostragem regular e mais próxima da referência em amostras agrupadas e com lacunas, ainda que enviesada [73]. Depósitos são o caso extremo de agrupamento com lacunas, então a CV em blocos é obrigatória. Já para T1, com geoquímica em malha, também são reportados métodos ponderados.
- **Sem *bootstrap* sobre *folds*.** Com quatro grupos, um intervalo por *bootstrap* sobre os *folds* seria pseudorreplicação. O resultado de cada grupo é reportado separadamente, com o p-valor do modelo nulo espacial descrito abaixo, e nunca uma média com intervalo de confiança sobre quatro pontos.

**Métricas pré-registradas:**

- **área até capturar**, S_k(q): a menor fração da AOI, tomada em ordem decrescente de escore, que contém a fração q do polígono do grupo k. É a métrica principal de T2, com q = 50%. É contínua e não satura como uma fração capturada num limiar fixo;
- fração capturada A_k(x%) em limiares estreitos, x ∈ {0,25%, 0,5%, 2%}, ou seja, ~160, ~320 e ~1.280 km² numa AOI de ~64.000 km² **[cálculo Itá]**. Os limiares de 0,25% e 0,5% são os decisivos; 2% é reportado só como referência;
- curva predição-área completa (fração de área × fração de rótulos capturados);
- AUPRC, MCC e acurácia balanceada para T1, sempre ao lado da prevalência;
- calibração (ECE) para T1, calculada como descrito em E8, com o *prior* de classe estimado;
- métrica VS = F1 × (1 − seletividade espacial) [68].

AUC sozinha não é reportada. O par (AUC espacial, fração de área) é obrigatório [66].

**Modelo nulo espacial.** Um nulo binomial (cada *fold* como Bernoulli com p = 0,02) é inadequado por dois motivos: p = 0,02 é a chance de um *ponto* cair no top 2%, e não a de 50% de um *polígono* cair lá, o que depende da autocorrelação do escore; e o ranqueamento aleatório é um adversário irrelevante, porque a ASA sozinha já o vence com folga. O nulo pré-registrado é o **deslocamento do polígono**: o conjunto de polígonos do grupo k é transladado e girado rigidamente para posições aleatórias dentro da AOI (fora das máscaras e sem sobrepor outros grupos), e S_k(50%) é recalculado *sobre o mesmo mapa de escore*. O p-valor é a fração de posições com S_k menor ou igual ao observado. Esse nulo preserva a autocorrelação do escore e a forma dos polígonos. O adversário que importa, porém, é o *baseline* B.

#### 3.3.7 Decomposição da incerteza

Três fontes, propagadas separadamente:

1. **Incerteza de dado.** Realizações estocásticas das camadas: variantes de nivelamento e sutura, realizações de krigagem gravimétrica, um conjunto de inversões MVI com vínculos diferentes (incluindo, em Pratinha I, as duas direções de magnetização publicadas, seção 4.3) e realizações de extração por LLM sorteadas pela confiança. Wang & Zuo (2026) mostraram que **a incerteza de dado domina a de modelo** em MPM (100 realizações × 100 passes) [72].
2. **Incerteza de modelo (epistêmica).** *Deep ensembles* [86] e MC dropout [87]. A separação entre epistêmica e aleatória segue Kendall & Gal [88].
3. **Incerteza de hipótese.** O método usa mais de um modelo de sistema (por exemplo, "Pratinha I é cúpula carbonatítica" contra "Pratinha I é corpo ultramáfico estéril"). Cada hipótese gera um mapa, e o Ciclo trata as hipóteses como partículas de alto nível [78].

**[inferência Itá]** Na APIP, investir em inversões melhores (MVI com vínculo) deve render mais que trocar a arquitetura da rede. Esta é uma previsão testável: a variância entre realizações de dado deve superar a variância entre membros do *ensemble*.

**Leitura operacional:**

- alta favorabilidade com baixa incerteza = alvo de campo;
- alta favorabilidade com alta incerteza = alvo de **medição** (Ciclo);
- baixa favorabilidade com alta incerteza = região "não informada", que nunca é rotulada como estéril.

---

### 3.4 Ciclo — decisão sequencial e valor da informação

#### 3.4.1 Formulação POMDP e política efetivamente usada

**Modelo e política são coisas distintas.** (i) O *modelo* do problema é um POMDP: ele diz o que é estado, ação, observação e recompensa. (ii) A *política* que a Itá vai usar na primeira fase é a **míope** (um passo à frente) da seção 3.4.2, que ranqueia medições por VOI/custo. Resolver o POMDP de forma não míope (POMCPOW) é um objetivo de pesquisa, comparado com a política míope só em simulação (fase 3 do plano). Toda afirmação deste documento sobre decisões em campo se refere à política míope, com a antecipação adaptativa de dois passos de 3.4.2 como regra de parada.

A KoBold descreve o seu Machine Prospector como modelos preditivos com incerteza quantificada, refinados com observações de campo [110]. A parte publicada e reproduzível desse núcleo é a de Mern & Caers (2023), *The Intelligent Prospector v1.0* [77], que a Itá segue. Num problema sintético 2D, com corpo de localização fixa e restrição de distância, o agente lavrou corretamente 95% do minério lucrativo, e 91,6% sem restrição, com até 25 medições. As crenças eram atualizadas por filtro de partículas hierárquico e as ações escolhidas por POMCPOW [77][80].

A extensão v2.0 planeja sobre **múltiplas hipóteses geológicas** e detecta cedo quando as hipóteses humanas estão erradas. Foi aplicada em um depósito de cobre sedimentar e ajudou a caracterizar um depósito de altíssimo teor na Zâmbia em 2023, sem números públicos na página lida [78]. Hall et al. (2022) mostram que a escolha ótima de furos muda quando se planeja um furo por vez ou dois em sequência [79].

**Formulação da Itá:**

- **Estado s = (h, m, z).**
  - h = hipótese de sistema (seção 3.2);
  - m = parâmetros geológicos contínuos (geometria da intrusão, profundidade do topo, espessura do regolito, teor);
  - z = estado regulatório (alvará, prazo restante, licenças).
- **Ações a:** o menu de medições (3.4.3), mais as terminais REQUERER, AVANÇAR (para sondagem de definição ou JV), ABANDONAR e DEVOLVER ÁREA.
- **Observação o ~ p(o | s, a):** operadores físicos diretos (magnético com campo da época, gravimétrico, gama com profundidade de penetração) mais modelos de ruído instrumental do módulo Campo.
- **Crença b:** filtro de partículas hierárquico, em que a partícula de nível superior é h [78].
- **Recompensa:** R = −c(a) a cada passo, em R$, e no término o valor esperado do terminal escolhido (3.4.4), também em R$.

No estágio atual da Itá, o terminal é o valor de um ativo de exploração (venda ou JV), e não a lavra, modelado como:

> E[V] = P(depósito econômico | b) × V_ativo − custos remanescentes.

V_ativo é usado como *variável de cenário* e não como estimativa. O *prior* de P(depósito econômico | carbonatito) parte de ~9% [47], com análise de sensibilidade a valores menores, pelo motivo da seção 3.2.1.

#### 3.4.2 Valor da informação por R$

Para a ação a com custo c(a), ambos **em reais**:

> VOI(a) = E_o[ max_d E[U | b, o, d] ] − max_d E[U | b, d],  e  ρ(a) = VOI(a) / c(a)  (adimensional: R$ por R$)

Aqui d é a decisão terminal (AVANÇAR, DEVOLVER ÁREA, ou continuar medindo) e U é a utilidade em R$ definida em 3.4.1.

**Unidades.** VOI está em R$ e é sempre relativo a uma decisão: uma medição que reduz a incerteza sobre um parâmetro que não muda a decisão tem VOI zero, por maior que seja a redução de entropia. Por isso o ganho esperado de informação (EIG, em bits) **não** é usado para ranquear ações. Ele aparece só como diagnóstico, rotulado como tal, por exemplo para mostrar quanto uma medição reduz a incerteza sobre a profundidade do topo, ao lado do VOI em R$ que efetivamente decide. Qualquer interface ou visualização da Itá que mostre "bits por real" está fora deste método.

- **Política usada (míope, padrão):** executa a ação de maior ρ(a), desde que ρ(a) > 1, ou seja, VOI(a) > c(a). Se nenhuma ação tem ρ > 1, aplica a antecipação adaptativa de dois passos descrita abaixo; só se ela também falhar, para de medir e toma a decisão terminal (seção 3.4.4).
- **Política de comparação (não míope):** POMCPOW sobre um horizonte de 5 a 25 ações, só em simulação.

**Limite conhecido da política míope.** A política míope subestima o valor de *sequências*: uma medição barata pode valer pouco por si e muito por decidir se vale pagar uma cara, e o caso dos furos em sequência de Hall et al. (2022) mostra isso [79]. Para não parar cedo demais por esse motivo, antes de qualquer parada a Itá calcula a **antecipação adaptativa de dois passos**: uma árvore em que a primeira medição a é fixa e a segunda, a′, é escolhida *conforme o resultado* o₁ da primeira, podendo também ser nenhuma (parar e decidir). O valor líquido da árvore, em R$, é:

> W₂(a) = E_o₁[ max{ max_d E[U | b, o₁, d],  max_a′ ( E_o₂[ max_d E[U | b, o₁, o₂, d] ] − c(a′) ) } ] − max_d E[U | b, d] − c(a)

O custo c(a′) só é cobrado nos ramos em que a′ é de fato executada. Verificar **pares fixos** (a e a′ sempre juntos) cobraria a segunda medição também nos ramos em que ela não seria feita. O exemplo trabalhado da nota "Escolher o próximo dado" mostra a diferença com *prior* de fertilidade de 5%: nenhuma medição isolada tem ρ > 1; o par fixo mag por drone + trado tem VOI conjunto de R$ 161 mil contra custo de R$ 310 mil e também falha; a árvore adaptativa (mag primeiro, trado só se o mag indicar topo raso e forma compatível, com probabilidade de 20%) tem valor líquido positivo, de R$ 19 mil. Com *prior* de 2%, todas as políticas param.

- **Uso de W₂ (só como regra de parada).** A ordem das ações continua sendo dada por ρ(a). W₂ entra apenas quando nenhuma ação tem ρ > 1: se max_a W₂(a) > 0, a parada é adiada e executa-se a primeira medição da árvore de maior W₂; depois de observar o₁, a crença é atualizada e a regra recomeça do zero (ρ primeiro, W₂ depois). A árvore é calculada sobre todas as ações do menu de 3.4.3 com custo cotado; como o menu tem poucas ações, o custo computacional é desprezível.

Fica pré-registrada a comparação, em simulação, entre a política míope com antecipação adaptativa de dois passos e o POMCPOW. **[inferência Itá]** Para medições baratas e redundantes (gama por drone, trado), a antecipação de dois passos pode ser suficiente. Para sondagem, horizontes mais longos devem pesar [79].

#### 3.4.3 Menu de medições e custos

Só são reportados custos que têm fonte. Os demais são **variáveis a cotar**, com faixa definida *depois* de cotações formais. Este documento não as preenche.

| Ação | Custo | Fonte / estado | Informação que gera |
|---|---|---|---|
| Ingestão de aerogeofísica pública | Grátis (antes, até R$ 300 mil) | [7] | Mag + gama regional |
| Aerolevantamento regional novo (referência SGB) | R$ 10,3 milhões por 20.329 km² (≈ R$ 507/km² [cálculo Itá]), com mag + gama + gravimetria *strapdown*, linhas de 250 m | [18] | Regional |
| Requerimento de alvará de pesquisa | Emolumento de R$ 1.352,54 por requerimento (ano-base a conferir com a tabela vigente [159]) | [132] | Direito de pesquisar |
| Taxa Anual por Hectare (TAH) | R$ 4,53/ha na primeira vigência do alvará e R$ 6,48/ha nas prorrogações, pela Resolução ANM nº 150/2024, em vigor desde 01/03/2024 [158]. Para 2.000 ha, ~R$ 9.060/ano na primeira vigência **[cálculo Itá]**. ⚠ A Resolução ANM nº 196/2025 atualizou a tabela a partir de 01/03/2025 [159], e os valores atualizados (anexo) não foram lidos; o número de 2024 é piso de referência. Multa por atraso de R$ 3.293,90 (ano-base a confirmar) | [130][158][159] | Custo de manter a área |
| Autorização SisCLATEN | Gratuita, prazo de até ~10 dias úteis | [114] | Licença de voo por projeto |
| Mag + gama por drone (≤ 25 kg; categoria do RBAC nº 100 a definir, ver 3.5.3) | A cotar | [118][120] | Detalhe de 25 m |
| HVSR em malha | A cotar ("muito baixo" relativo) | [126] | Espessura do saprolito |
| Trado de 4" até 20 m + pXRF | A cotar | [52][123] | Perfil químico do regolito |
| Lixiviação (NH₄)₂SO₄ + ICP-MS | A cotar | [49] | Fração trocável |
| Gravimetria terrestre | A cotar | — | Operador anelar local (fase prospectiva) |
| Sondagem | A cotar com sondadoras no Brasil, com fonte primária | — | Teste direto |

#### 3.4.4 Regras de parada e abandono (pré-registradas)

O método tem **uma só regra de decisão**, mais restrições e uma salvaguarda de auditoria que não decide sozinha.

1. **Regra única (parada e decisão terminal).** Enquanto existir ação com VOI(a) > c(a) (ρ > 1), executa a de maior ρ. Se nenhuma existir, mas alguma árvore adaptativa de dois passos tiver W₂(a) > 0 (3.4.2), executa a primeira medição da árvore de maior W₂ e reavalia. Quando nem ação nem árvore passarem, para de medir e escolhe o terminal de maior valor esperado: AVANÇAR se E[V | b] > 0; DEVOLVER ÁREA (ou ABANDONAR) se E[V | b] ≤ 0. Tudo em R$.
2. **Salvaguarda de auditoria (não é regra de parada).** Se a probabilidade posterior de todas as hipóteses "férteis" cair abaixo de 0,02 (ordem de ¼ da taxa-base de Simandl) e a regra 1 ainda indicar VOI > c, isso sinaliza que o VOI positivo vem da cauda de V_ativo, um parâmetro de cenário, e não de evidência. A situação dispara uma revisão humana do conjunto de hipóteses e da faixa de V_ativo antes da próxima medição. A salvaguarda existe para evitar a "última medição" infinita, mas a decisão continua sendo tomada pela regra 1, depois da revisão.
3. **Restrição de prazo.** O alvará vale de 1 a 3 anos, com uma prorrogação de até igual período. O relatório final de pesquisa é obrigatório no prazo, seja qual for o resultado. Sem ele, o título é cancelado [130]. O horizonte do POMDP é truncado pelo prazo restante em z, e o custo de oportunidade do prazo entra em c(a).
4. **Restrição territorial.** Ações em células com restrição absoluta (3.6) têm custo infinito.
5. **Registro.** Toda decisão de parada é registrada com a crença b no momento. O relatório final tem valor regulatório nos dois sentidos: quando identifica minerais críticos, o projeto pode entrar no CNPMCE (Lei 15.506/2026, art. 29, I [30]); quando é negativo, cumpre a obrigação legal, evita o cancelamento do título e documenta a área para quem vier depois.

---
### 3.5 Campo — sensores, plataformas e regulação de operação

#### 3.5.1 Pilha de sensores por tipo de depósito

A ordem vai do mais barato por km² e por decisão ao mais caro, e é indicativa. A escolha da medição seguinte em cada alvo segue a regra única do Ciclo (executar a de maior VOI/c enquanto VOI > c, com antecipação adaptativa de dois passos antes de parar, seção 3.4.4), e não um sequenciamento fixo.

| Etapa | Carbonatito Nb–ETR sob regolito | Argila iônica | BIF | Pegmatito LCT |
|---|---|---|---|---|
| 0 | Aeromag + gama SGB; gravimetria pública | Gama SGB (eTh, eU) + MDE + LITO | Aeromag SGB + gravimetria regional | Sentinel-2/Landsat (PCA, razões), ASTER pré-2008 |
| 1 | Mag por drone (GSMP-35U ou MagArrow II) | Gama por drone (Medusa MS-700/1000) | Mag por drone | LIBS (Z-901 Li) em rocha e solo |
| 2 | Gama por drone | HVSR em malha | Gravimetria terrestre, ou FTG/Falcon na escala distrital | Mag + gama por drone |
| 3 | Gravimetria terrestre (operador anelar, com regolito como parâmetro de incômodo) | Trado de 4" + pXRF (55 kV, anodo de W) | pXRF (Fe, Si, Al, P, Mn) | SWIR de mão / hiperespectral por drone |
| 4 | Trado/aircore no perfil + pXRF (Nb, ETR) | Lixiviação (NH₄)₂SO₄ + ICP-MS | RC/diamantado + escaneamento de testemunho | Geoquímica de solo (pXRF: Rb, Cs, Sn, Nb, Ta) |
| 5 | Opcional: AMT/MT ou ANT | Aircore/diamantado para *twins* e QA/QC | — | RC/diamantado |

Base da tabela: [118]–[129], [141].

#### 3.5.2 Especificações que importam para o modelo de observação

**Magnetômetros de drone.**

- **MagArrow II:** vapor de césio bombeado a laser, ruído típico de 0,005 nT/√Hz rms, 1000 Hz sincronizado a 1PPS, 1,2 kg sem bateria [118].
- **GEM GSMP-35U:** potássio, sensibilidade de 0,0002 nT a 1 Hz, precisão absoluta de ±0,1 nT, ~1,0 kg [119].

Para o simulador do Ciclo, o ruído que domina é o de compensação da plataforma e o de posicionamento, muito acima do ruído intrínseco do sensor. Esses ruídos são estimados em voos de repetição; a ficha técnica dá só o limite inferior.

**Gama de drone.**

| Equipamento | Cristal | Peso |
|---|---|---|
| Medusa MS-350 | CsI 3×3" (350 ml) | 2,7 kg |
| Medusa MS-700 | CsI 3×6" (700 ml) | 4,7 kg; até 5 Hz |
| Medusa MS-1000 | CsI 3×9" (1000 ml) | 6,7 kg |

Fonte: [120]. O aerolevantamento tripulado do SGB usa 2.560 in³ (~42 L) de NaI voltados para baixo [13]. O drone compensa o volume uma ordem de grandeza menor voando mais baixo e mais devagar. O tempo de integração por célula entra no modelo de observação como estatística de Poisson.

**Hiperespectral.** HySpex Mjolnir VS-620: 400–2500 nm, 490 bandas, < 6,5 kg com IMU, GPS, DAU e bateria, ~30 min de voo [122]. Não foi encontrado provedor comercial de hiperespectral aerotransportado com SWIR no Brasil (pesquisa da Itá, dez/2026).

**pXRF.** Vanta Max com tubo de 55 kV e anodo de W, recomendado para ETR leves (La, Ce, Pr, Nd, Sm, Eu, Gd), 1,9 kg [123]. Limites:

1. **não mede Li**;
2. **não mede a fração trocável**: TREO por pXRF não caracteriza IAC;
3. Nb e ETR em matriz laterítica rica em Fe exigem calibração local contra laboratório, com intervalo de predição reportado.

**LIBS.** SciAps Z-901 Li: configuração de 380–680 nm calibrada de fábrica para pegmatito, argila e mica-xisto, microanálise de 100 µm, laser classe 3b [124]. O LOD para Li não foi confirmado. Em 76 amostras de itabirito e hematitito (Geotek/Vale), as correlações LIBS × XRF foram fracas a moderadas para Fe e Si e melhores para Al (R² ~0,81) e Mn (~0,67) [125]. **LIBS não substitui XRF em BIF.**

**Trado e regolito.** Na Caldeira, o recurso foi definido em boa parte com trado vertical de 4" até 20 m: 1.396 furos e 12.963 amostras, com diamantado PQ/HQ até 48,1 m e aircore de 3" até 73 m [52]. **[inferência Itá]** Para IAC, o trado raso cumpre o papel de amostragem barata e densa que, em outros contextos, é feito por sondas leves próprias.

Nos carbonatitos, os perfis são de 80–250 m [35]. O trado só amostra o topo, o que basta para o vetor "química do pedolito", mas não para a espessura mineralizada.

**HVSR.** A frequência de ressonância é inversamente proporcional à profundidade da interface entre camada mole e substrato rígido. Funciona melhor em material fino com bom contraste e depende do modelo de velocidade [126]. A Itá calibra a curva frequência → espessura com furos de trado no mesmo projeto, nunca com uma curva de literatura.

**TEM por drone.** O estado da arte em 2026 ainda é raso: o UAV-HTEM-5M tem 14,94 kg, 2.250 Am² e alcança até 50 m [127]. Serve para regolito e água, não para condutores profundos. Não faz parte da pilha inicial.

#### 3.5.3 Enquadramento de drone (ANAC, RBAC nº 100)

**Mudança regulatória de 2026.** A ANAC aprovou o **RBAC nº 100** pela Resolução nº 805, de 15/06/2026, que substitui integralmente o RBAC-E nº 94 [116][160]. Atos emitidos sob o RBAC-E 94 continuam válidos até serem revogados, e algumas exigências antigas podem ser mantidas, a critério das superintendências, até 16/06/2028 [160]. O enquadramento passa a ser por **categoria de operação** (aberta, específica, certificada) e depende das características do voo, e não só do peso [116][161]:

| Categoria | Condições (resumo do RBAC 100) | Consequência para a Itá |
|---|---|---|
| Aberta | Peso em voo ≤ 25 kg; operação VLOS ou EVLOS; até 120 m acima do solo; área distante de terceiros (≥ 30 m horizontais de pessoas não envolvidas); avaliação de risco operacional por cenário (100.5(a)(1); 100.3(a)(2)) [116] | Voos de mag e gama em linha de visada, em fazendas sem terceiros próximos |
| Específica | Qualquer operação que não cumpra um requisito da aberta, por exemplo BVLOS; exige cenário padrão publicado pela ANAC ou autorização operacional; COE quando o cenário ou a complexidade pedirem (100.5(a)(2); 100.103(a); 100.501(b)) [116] | Malhas longas além da linha de visada, provável para levantamentos de vários km² |
| Certificada | Maior risco [161] | Fora do escopo |

Exigências gerais do RBAC 100 relevantes para a operação [116]: cadastro de toda aeronave não tripulada na ANAC, vinculado a CPF ou CNPJ, válido por 24 meses (100.301); exame teórico da ANAC para todo piloto remoto (100.13(b)), com dispensa de cumprimento até 31/12/2026 [160]; e seguro de danos a terceiros (100.37(a)). Somam-se a autorização de espaço aéreo no DECEA e a homologação de rádio na ANATEL, que não foram reconferidas nesta versão.

**Decisão de projeto:** a pilha inicial usa plataformas de até 25 kg (mag, gama MS-700/1000 e Mjolnir em drone médio, como DJI M300/M350/M400 ou IF800/IF1200A). A categoria de cada campanha (aberta ou específica) é definida pelo plano de voo, e a hipótese de trabalho é que malhas de levantamento além da linha de visada caem na categoria específica. O enquadramento será confirmado com o operador Categoria A (3.5.4) antes do primeiro voo.

#### 3.5.4 SisCLATEN e o modelo de parceria

**A regra.** Aerolevantamento comercial é exclusivo de pessoa jurídica brasileira inscrita no Ministério da Defesa (Decreto-Lei 1.177/1971; Decreto 2.278/1997). Cada projeto pede autorização no SisCLATEN (formulário F/AAFA, com .kml da área), gratuita e com prazo de até ~10 dias úteis. O MD publica uma lista de plataformas e sensores RPA, ou seja, **drones também entram** [113][114].

**Quem já está inscrito** (Categoria A):

- LASA Prospecções S.A. ("XCALIBUR MPH BRASIL"), válida até 10/12/2027;
- Geotech Brasil Ltda. [115].

**Modelo da Itá, em duas fases:**

1. **Fase 1.** Subcontratar uma empresa Categoria A como operadora e autorizada dos voos. A Itá entrega o plano de voo otimizado pelo Ciclo, os sensores e o processamento.
2. **Fase 2.** Avaliar a inscrição própria de PJ brasileira. Isso também permitiria à Itá ser parceira local de provedores estrangeiros (não foi encontrada operação da Fleet Space no Brasil; pesquisa da Itá, dez/2026).

⚠ **Questão jurídica aberta.** Não está claro se levantamento magnético por drone sobre área própria, feito para uso interno, configura "aerolevantamento" sujeito a inscrição. O parecer jurídico é condição para iniciar a fase 2.

**CNEN.** Gama passivo, mag, EM, MT e hiperespectral não usam fonte radioativa. A perfilagem com fonte (densidade gama-gama, nêutron) cai na CNEN NN 6.07, que exige licenças, supervisor de proteção radiológica, equipe mínima de 2 pessoas e outras obrigações [117]. **Decisão:** perfilagem nuclear sempre terceirizada. A exigência de registro dos tubos de raios X do pXRF na CNEN não foi confirmada e será consultada antes da compra.

---

### 3.6 Território — direitos, restrições e licença social

**Princípio:** uma célula só é candidata a alvo se puder ser licenciada com responsabilidade. Por isso, Território é uma máscara aplicada *antes* do ranqueamento e um custo dentro do Ciclo, nunca um filtro *a posteriori*.

#### 3.6.1 Direitos minerários

**SIGMINE** [26][27]:

- shapefile de polígonos, com área em hectares;
- desde 2026, os dados abertos estão em dadosabertos.anm.gov.br;
- processos inativos vêm sem titular, substância, fase e último evento;
- os polígonos são declaratórios, e a substância é a requerida, não a comprovada.

O join com o Cadastro Mineiro é feito por número e ano do processo [26].

**Classificação de cada célula do cubo:**

- livre;
- onerada (com titular e fase);
- em disponibilidade, ou seja, oferta pública ou leilão. A 9ª Rodada tem ~7.000 áreas e foi adiada em 2026 por problemas orçamentários e de integração com a B3 [29].

**Regras do alvará:**

- o requerimento é um único polígono em SIRGAS 2000 [132];
- área máxima de **2.000 ha** para minerais metálicos e de fertilizantes, e de **10.000 ha** na Amazônia Legal para essas substâncias e para o caulim (Portaria DNPM 155/2016, art. 42) [131];
- prazo de 1 a 3 anos, com uma prorrogação até igual período, pedida até 60 dias antes do vencimento [130];
- TAH paga anualmente até a entrega do relatório final [130].

⚠ A vigência do art. 42 depois das consolidações normativas da ANM não foi verificada. O Decreto 9.406/2018 remete a área máxima a "Resolução da ANM" [130].

**[inferência Itá]** Para ETR e Nb (metálicos), 2.000 ha ≈ 20 km² cabem um carbonatito médio com halo (~10 km² [47]), mas não Serra Negra (~65 km²). Um alvo grande exige vários requerimentos adjacentes. O otimizador de polígonos do Território maximiza a favorabilidade integrada sob esse limite.

#### 3.6.2 Restrições ambientais e de patrimônio

| Camada | Fonte | Tratamento |
|---|---|---|
| Unidades de conservação (CNUC, ago/2025, CC BY) | MMA [133] | Proteção integral: máscara absoluta (Lei 9.985/2000 [138]). Na APIP, o PN da Serra da Canastra é restrição crítica [133]. Uso sustentável e zonas de amortecimento: custo e análise caso a caso |
| Terras indígenas | FUNAI, WFS `Funai:tis_poligonais`, atualizado mensalmente [134] | Máscara absoluta. A mineração em TI depende de autorização do Congresso e de lei específica (CF art. 231, §3º [139]) |
| Territórios quilombolas | IBGE 2022 / INCRA [135] | Máscara de *exclusão de atividade* até que haja consulta prévia, livre e informada **conduzida pelo Estado** (Convenção OIT 169, consolidada no Decreto 10.088/2019 [140]; na Convenção, comunidades quilombolas entram como povos tribais). Só os territórios delimitados oficialmente estão na base, então comunidades não delimitadas exigem levantamento de campo |
| Sítios arqueológicos | IPHAN/CNSA; camada SIRGAS só para GO (SIGA-GO) [137] | *Buffer*; a localização pode ser imprecisa ou sigilosa |
| Hidrografia e APP | ANA BHO 2017 [136] | APP como custo; mananciais como restrição |

#### 3.6.3 Licenciamento

A pesquisa com guia de utilização (extração em fase de pesquisa, Decreto 9.406/2018, art. 24 [130]) exige licença ambiental. O enquadramento depende do órgão estadual (em MG, o sistema COPAM/SEMAD). ⚠ As exigências específicas de cada atividade de pesquisa sem extração (trado, sondagem, abertura de acesso) não foram verificadas nesta versão. O módulo guarda uma tabela "atividade × órgão × exigência" que será preenchida com parecer especializado. Não se presume dispensa.

#### 3.6.4 Lei 15.506/2026

A Lei 15.506, de 16/09/2026, institui a Política Nacional de Minerais Críticos e Estratégicos [30]. Para o Território, importam:

- **art. 28:** cria o Cadastro Nacional de Projetos de Minerais Críticos e Estratégicos (CNPMCE), público e integrado ao SIGMINE. Os instrumentos de fomento só se aplicam a projetos cadastrados e habilitados pelo CIMCE;
- **art. 29:** inclui projetos com relatório final de pesquisa que identifique minerais críticos;
- **FGAM:** até R$ 2 bilhões (art. 9);
- **PFMCE:** crédito fiscal de até 20% até 2034 (arts. 17–18) [30].

O regulamento e a data de operação do cadastro não estavam confirmados em dez/2026. **[inferência Itá]** O desenho da lei dá peso ao *relatório final* de pesquisa, mais do que ao anúncio de descoberta. Isso converge com a regra 5 da seção 3.4.4: documentar bem cada área, positiva ou negativa.

#### 3.6.5 Engajamento comunitário

O protocolo é obrigatório antes de qualquer atividade de campo intrusiva (trado em diante):

1. mapear superficiários e comunidades. O Código de Mineração prevê renda e indenização ao proprietário do solo;
2. apresentar o plano de campo em linguagem não técnica;
3. registrar as objeções e responder a elas;
4. em terras indígenas ou territórios quilombolas, só avançar depois de consulta prévia, livre e informada **conduzida pelo Estado**, que é o titular dessa obrigação pela Convenção OIT 169 [140], e respeitar os protocolos autônomos de consulta das comunidades. A Itá não "faz" consulta prévia: ela pode solicitá-la ao órgão competente, fornecer informação e se submeter ao resultado. A Convenção trata de povos indígenas e tribais; quilombolas entram como tribais. Outras comunidades tradicionais sem esse enquadramento seguem o protocolo de engajamento dos itens 1–3 e 5;
5. restituir os dados: resultados que afetem o uso da terra são devolvidos ao proprietário.

O custo e o tempo desse protocolo entram em c(a) no Ciclo, com o mesmo estatuto que o custo de um voo.

---
## 4. Estudo de caso proposto: Projeto Alto Paranaíba

> Esta seção é o **plano** do experimento. Os critérios de sucesso foram escritos antes de qualquer treino; o protocolo de E1–E9 congelado, com baselines, data e hash, é o entregável da fase 0 e sai antes da primeira execução.

### 4.1 Pergunta

Um modelo treinado só com dados públicos de cobertura homogênea consegue reencontrar complexos carbonatíticos e intrusões menores que ele nunca viu, melhor que o melhor atributo geofísico isolado, em especial onde esse atributo é fraco? Se conseguir, que outras células, fora dos direitos minerários onerados, ele aponta como as mais informativas para medir?

### 4.2 Área de interesse e cubo

- **AOI:** 17,8–20,3°S, 46,0–48,2°W. **[cálculo Itá]** São ~278 km N–S × ~231 km E–W ≈ 64.000 km². A área cobre Catalão I/II, Araxá, Tapira, Serra Negra, Salitre, Pratinha I (19°45'S, 46°10'W [42]), o supercampo kimberlítico de Coromandel–Três Ranchos [24] e o domínio Mata da Corda.
- **CRS:** SIRGAS 2000 / UTM 23S (EPSG:31983). **[cálculo Itá]** A borda oeste fica ~3,2° fora do meridiano central de 45°W. O fator de escala chega a ~1,001 e a distorção de área a ~0,2%, desprezível para frações de área. Todas as frações são calculadas em área geodésica.
- **Célula:** 100 m no cubo-mestre (~6,4 milhões de células), com camadas nativas mais grossas reamostradas e marcadas por `resolução_nativa`.

**Camadas:**

| Camada | Dataset (código) | Parâmetros-chave | Fonte |
|---|---|---|---|
| Mag + gama, núcleo MG | Área 7 Patos de Minas–Araxá–Divinópolis, **GeoSGB 3069** (CODEMIG/CPRM, LASA, 2005–06) | Linhas N–S a 400 m; ~100 m de altura; Cessna Caravan C208; Scintrex CS-2; K, eU, eTh, CT. ⚠ Linhas de controle: 8 km [10] ou 800 m [11]. Os parâmetros vêm de fontes secundárias (um TCC [10] e resumos [11][12]); o relatório final do levantamento ainda não foi lido e prevalece sobre eles quando for | [9][10][11][12] |
| Mag + gama, lado GO | Faixa Brasília Sul, **GeoSGB 3066** (LASA, abr–jun/2005) | 500 m N–S; controle a 5 km E–W; 100 m; CS-2; GR-820 de 256 canais (2.560 + 512 in³); 75.188 km lineares; limite sul em 18°37'30"S; SAD-69, UTM MC 51°W | [13] |
| Mag + gama, norte | Área 1 COMIG (2001) | 250 m N30°W/N30°E; controle a 2.000 m; 100 m; 18.882 km² (código GeoSGB não confirmado) | [15] |
| Aerogeofísica antiga | "Alto Paranaíba", **GeoSGB 1017** | Parâmetros não confirmados; usada só depois de verificação | [9] |
| Gravimetria | Estações SGB (FeatureServer, mai/2026: `anom_bougu`, `anom_ar_li`; maxRecordCount = 1000; EPSG:3857) + IBGE (> 35 mil estações nacionais) | Krigagem com variância | [19][145] |
| Gravimetria regional | Mapa Gravimétrico do Brasil (Santos et al. 2022) e XGM2019e (grau 2190, ~9 km) | Só regional | [20] |
| Geoquímica | GEOQ, Plataforma Geoquímica, Atlas MG; "Chaminés Alcalinas Oeste de MG" (1978, via OCR) | clr por bacia | [21][22][23][9] |
| Geologia | Cartas 1:100.000 CODEMIG/UFMG 2013 (Coromandel SE.23-Y-A-II, Lagamar, Monte Carmelo, Patos de Minas, Guarda-Mor, Paracatu, Unaí) + Milionésimo (SE.23, SE.22) | Lacunas em Araxá, Ibiá, Uberaba e Catalão | [9] |
| Relevo e satélite | Copernicus GLO-30; Sentinel-2 da estação seca; MapBiomas Col. 10 | Máscaras de dossel | [104][105] |
| Território | SIGMINE, CNUC, FUNAI, IBGE quilombolas, ANA BHO | Máscara | [26][133]–[136] |

**Excluídos do experimento retrospectivo:** as 348 estações gravimétricas do IAG em Serra Negra/Salitre [12], a gravimetria terrestre de detalhe publicada sobre Araxá (IAG-USP) e sobre Catalão I e II [43], toda magnetometria terrestre e toda informação de furo. O motivo é o vazamento por densidade de dado (3.3.3).

### 4.3 Rótulos

- **Positivos T2:** Catalão I, Catalão II, Araxá, Tapira, Serra Negra e Salitre I–III, organizados nos grupos G1–G4 da seção 3.3.6. Cada complexo é rotulado pelo polígono mapeado no LITO, e não por um ponto.
- **Positivos T1:** os corpos do informe de 2017 dentro da AOI [24]; Ferragem 7, 8, 10, 11 e 19 [10]; o kimberlito Limeira I [147]. Dentro de T1, o subconjunto **T1-fraco** reúne os corpos cuja amplitude pico a pico do campo anômalo no grid regional é menor que 100 nT. Esse subconjunto é definido na fase 0 a partir do dado bruto, sem nenhum modelo, e publicado com o protocolo. É nele que a ASA é fraca e que a comparação com o *baseline* é decisiva.
- **Teste cego:** **Pratinha I**. Anomalia tripolar de ~50 km no eixo maior, sem afloramento; residual de ~−691 a 292 nT; volume modelado de ~950 km³ [41]. Pratinha I **nunca** entra como rótulo. Ela é o único teste disponível de "intrusão grande sem afloramento".
  - ⚠ **Direção de magnetização total divergente entre as fontes.** Louro & Mantovani (2010), pelo método de Fedi, dão I = +25,6°, D = −35,2° [42]. Louro (2013) obtém primeiro I = +30,4°, D = −40,9° pelo MinMax de RTP iterativa; como esse par gerou ajuste ruim, inverte o sinal da inclinação e refina para I = −5,0°, D = −40,9°, com Q ≈ 0,53 [41].
  - ⚠ **Incoerência interna.** **[cálculo Itá]** Com Q = 0,53 e o campo indutor de 2005,5 em Pratinha I (I −29,7°, D −20,7°), a maior inclinação resultante possível, para qualquer direção da remanência, é de ~+2°. Uma resultante de +25,6° exigiria Q ≳ 0,8. Ou seja, o Q de Louro (2013) é compatível com a direção de Louro (2013), mas não com a de Louro & Mantovani (2010). As duas soluções entram como hipóteses alternativas no conjunto de inversões (seção 3.3.7), e nenhuma é tratada como verdade.
  - ⚠ **Susceptibilidade divergente.** Louro (2013): ~0,125 SI no corpo contra 10⁻⁴–10⁻⁵ SI nas encaixantes [41]. Louro & Mantovani (2010): contraste de ~0,13–0,2 SI conforme o grupo de inversões, corpo estimado em 0,14–0,25 SI e encaixantes em 0,01–0,05 SI [42].
- **Rótulos negativos:** não há. Unidades sedimentares espessas da Bacia do Paraná a oeste só entram como "não rotulado de baixa propensão".

### 4.4 Experimentos e critérios pré-registrados

**Notação:**

- G1–G4 = grupos espacialmente independentes (seção 3.3.6); **N = 4** (ou 3, pela regra de fusão de Araxá e Tapira, decidida antes de qualquer treino);
- LOGO = *leave-one-group-out*, com *buffer* b = 15 km a partir das bordas dos polígonos do grupo retirado;
- S_k(q) = área até capturar: menor fração da AOI, em ordem decrescente de escore, que contém a fração q do polígono do grupo k, com o grupo k fora do treino. Métrica principal, com q = 50%;
- S_k\*(q) = valor mínimo possível de S_k(q), obtido por um ranqueamento perfeito (a área do próprio polígono, vezes q, dividida pela área da AOI);
- A_k(x%) = fração do polígono do grupo k contida nas x% de área de maior escore, x ∈ {0,25%, 0,5%, 2%};
- B = *baseline* de um atributo só: ranqueamento puro pela ASA na resolução do cubo. B′ = o mesmo com a NSS. Nos critérios, "o *baseline*" é o melhor dos dois em cada grupo;
- p_k = p-valor do nulo de deslocamento do polígono (seção 3.3.6).

**Desempenho do *baseline*, publicado antes (fase 0).** Calcular B e B′ não envolve treinar modelo. Por isso, S_k(50%) e A_k(x%) de B e B′ para G1–G4, a AUPRC de B em T1 e T1-fraco, e o escore de B em Pratinha I serão calculados e publicados **junto com o protocolo e o seu hash**, antes de qualquer treino. Isso fixa o adversário com antecedência e permite ver, antes, onde o teste tem espaço para ser informativo.

**Regra de teto (pré-registrada).** Um grupo k está **saturado para o *baseline*** se S_k^B(50%) ≤ 2 × S_k\*(50%), isto é, se o *baseline* já está a menos de um fator 2 do ranqueamento perfeito. Num grupo saturado, o modelo não tem como vencer o *baseline* por margem relevante, e a comparação E2 não é feita nele. Um critério de "≥ 5 p.p. em A_k(2%)" seria vazio: como os complexos da APIP estão entre as maiores anomalias magnéticas da província, com centenas a milhares de nT, e o top 2% da AOI tem ~1.280 km² contra ~180 km² de área somada aproximada dos complexos **[cálculo Itá]** (~157 km² dos complexos com área no inventário, mais Salitre I–III), a ASA provavelmente já teria A_k(2%) ≈ 1, e o E2 "falharia" por teto, publicando "o ML não agrega" por um artefato de métrica.

| # | Experimento | Critério de sucesso (pré-registrado) | O que falsifica |
|---|---|---|---|
| E1 | LOGO sobre os 4 grupos, modelo completo | Em ≥ 3 de 4 grupos: S_k(50%) ≤ 0,5% da AOI (~320 km²) **e** p_k ≤ 0,05 no nulo de deslocamento do polígono. Cada grupo é reportado separadamente; não há intervalo por *bootstrap* | ≤ 1 de 4 grupos |
| E2 | Modelo contra o *baseline*, tarefa T2, só nos grupos não saturados | Em todos os grupos não saturados, menos no máximo um: S_k^modelo(50%) ≤ 0,5 × S_k^baseline(50%) (o modelo precisa de metade da área). Exige pelo menos 2 grupos não saturados | Se o *baseline* empatar ou vencer nos grupos não saturados, **o ML não agrega em T2** e isso é reportado. Se houver menos de 2 grupos não saturados, E2 é declarado **não informativo por teto**, e isso não conta como sucesso nem como falha |
| E2-T1 | Modelo contra o *baseline* em T1-fraco (intrusões pequenas, < 100 nT), CV em blocos de ≥ 25 km | AUPRC do modelo ≥ 1,5 × a do *baseline* e ≥ 2 × a prevalência, **e** área até capturar 50% dos corpos de T1-fraco ≤ 0,5 × a do *baseline*. O modelo precisa vencer o *baseline* em ≥ 2/3 dos blocos que contêm corpos de T1-fraco | Modelo ≤ *baseline*: a integração não agrega onde a ASA é fraca. **Este é o teste decisivo da abordagem** (seção 4.5) |
| E3 | Complexos pequenos dentro dos grupos retirados: Catalão II (~14 km²), Salitre II e Salitre III | A_j(0,5%) ≥ 0,5 em ≥ 2 de 3, com o grupo inteiro fora do treino. Reportado ao lado do *baseline*. Ressalva: Salitre II e III estão no mesmo grupo, então os três casos não são independentes | Nenhum dos 3 nos 2% superiores. Testar Serra Negra, o maior complexo, seria testar o caso mais fácil |
| E4 | Ablação de remanência | Em G4 (Tapira, +65,9°/169,5°) e no corpo NW de Salitre I (+48,3°/−155,4°) [41]: S(50%) com o conjunto pouco sensível à direção {ASA, NSS, tilt sobre a ASA, \|M\| da MVI} menor que com o conjunto dependente da direção {TMI, RTP, tilt sobre o TMI}, nos dois casos | Se os dois conjuntos renderem igual, a remanência não é limitante nesta escala, e é revista a ênfase da seção 3.3.1 |
| E5 | Pratinha I, cego | (a) Centro da anomalia dentro do 0,5% de maior escore em T1, reportado ao lado do *baseline*. Por ser uma anomalia forte, (a) é verificação de sanidade, não teste de valor agregado. (b) O teste real: incerteza epistêmica em T2 acima da mediana das células do 5% superior, e as duas direções de magnetização de 4.3 mantidas como hipóteses no conjunto de inversões | Se Pratinha I sair com T2 alto e incerteza baixa, o modelo está sobreconfiante sobre um corpo sem nenhuma observação de mineralização |
| E6 | Ruído Mata da Corda | ≤ 25% da área do 0,5% superior sobre polígonos do Grupo Mata da Corda (reportado também para o 2% superior e para o *baseline*) | > 50%: o modelo aprendeu "rocha magnética" e não "intrusão" |
| E7 | Viés de amostragem dos rótulos | Com a **propensão pré-descoberta** (seção 3.3.3: malha viária e núcleos urbanos das cartas IBGE de 1950–70, processos DNPM com data anterior à descoberta de cada complexo, ajuste com exclusão de *buffers*) como único atributo: S_k(50%) ≥ 5% da AOI em ≥ 3 de 4 grupos, ou seja, o esforço pré-descoberta sozinho não localiza os complexos | S_k(50%) ≤ 2% da AOI em ≥ 3 de 4 grupos: os rótulos estão explicados pelo esforço exploratório e as métricas de E1–E3 passam a ser reportadas com ponderação por propensão e marcadas como possivelmente contaminadas. Valores intermediários: confusão parcial, reportada |
| E7b | Propensão atual (controle de causalidade reversa) | Sem critério de sucesso. Repetir E7 com estradas, cidades e processos atuais. Espera-se que ela localize os complexos, porque a infraestrutura cresceu por causa das minas; a diferença entre E7b e E7 mede o tamanho do problema | Não se aplica. Serve para documentar por que um E7 com covariáveis atuais falharia por construção |
| E8 | Calibração de T1 sob PU | O *prior* de classe é estimado antes (TIcE [153], ou a constante c de Elkan & Noto [81]) e reportado com intervalo. O ECE é calculado **só nas intrusões rotuladas**, contra as probabilidades corrigidas pelo *prior*, em CV em blocos de 25 km: ECE ≤ 0,1. Tratar não rotulados como negativos daria ECE enviesado por construção, e isso não é feito | ECE > 0,2, ou *prior* de classe não identificável (intervalo que cobre mais de uma ordem de grandeza), caso em que a calibração é declarada não verificável |
| E9 | Incerteza | Variância entre realizações de dado > variância entre membros do *ensemble* em ≥ 60% das células do 5% superior (hipótese de [72]) | Se a de modelo dominar, o investimento vai para arquitetura antes de inversão |

O operador anelar gravimétrico **não entra** em E1–E9 (seção 3.3.2).

**Teste prospectivo de campo (fase 4).** Confirmar as anomalias com magnetometria de drone contra controles magneticamente quietos tornaria o teste circular: o escore é construído em grande parte com magnetometria, o ruído de drone (0,1–1 nT) faz "5× o ruído" ser cumprido por qualquer dique máfico, kamafugito ou solo magnético, e "eTh > 2× a mediana local" é comum sobre couraça ferruginosa sem relação com carbonatito. O desenho pré-registrado:

- **Seleção dos alvos.** As N_a = 10 células-alvo mais informativas pelo Ciclo, em área livre no SIGMINE e sem máscara.
- **Controles pareados.** N_c = 10 células-controle, pareadas 1:1 com os alvos por escore de propensão sobre as covariáveis que o teste *não* deve medir: percentil da ASA regional, unidade geológica (LITO), presença de Grupo Mata da Corda, classe de uso do solo e espessura de regolito estimada, e acesso. O controle de cada par é sorteado entre as células com covariáveis equivalentes e escore do modelo abaixo da mediana. Assim, alvo e controle têm o mesmo sinal magnético regional, e o teste mede o que o modelo acrescenta *além* da ASA. Controles sorteados "entre os 50% inferiores" cairiam em células magneticamente quietas e tornariam o teste trivial.
- **Cegueira.** Equipes de drone, de trado e o laboratório não sabem quais células são controle.
- **"Anomalia confirmada" por observável independente do escore** (definida antes):
  - **critério principal:** geoquímica de trado no pedolito, com pXRF conferido por laboratório (ICP), com Nb, P₂O₅, ΣETR ou Ba/Sr acima do percentil 95 da mesma unidade LITO no fundo regional (GEOQ / Atlas MG [21][23]), em pelo menos 2 furos adjacentes;
  - **critério alternativo:** baixo gravimétrico local em levantamento terrestre próprio, depois de descontado o efeito do regolito estimado (seção 3.3.2);
  - a magnetometria de drone serve para **geometria** (posicionar o trado e estimar dimensão e profundidade por modelo direto, em nT absolutos ligados a um corpo de diâmetro mínimo de 300 m), e **nunca** confirma sozinha.
- **Taxa esperada nos controles.** Estimada na fase 0 por simulação sobre as amostras do fundo regional na mesma unidade (com o critério de 2 furos adjacentes) e publicada com o protocolo. A simulação inclui o efeito de testar quatro elementos (Nb, P₂O₅, ΣETR, Ba/Sr): o critério "qualquer um dos quatro" eleva a taxa de fundo, e esse número não é fixado antes de calculá-lo.
- **Critério:** taxa de confirmação nos alvos maior que nos controles, com teste exato de Fisher unilateral p < 0,05 e pelo menos 4 confirmações entre os alvos. **[cálculo Itá]** Com 10 + 10 células, o teste só detecta efeitos grandes: 4/10 contra 0/10 dá p ≈ 0,043; 5/10 contra 0/10, p ≈ 0,016; 6/10 contra 1/10, p ≈ 0,029; 5/10 contra 1/10, p ≈ 0,070 (não significativo). Um critério de "≥ 3 vezes a taxa dos controles", com 5 controles, seria quase garantido e estatisticamente vazio.
- **Ressalva.** Anomalia confirmada é evidência de que o ranqueamento carrega informação física; ela não é depósito. Pela taxa-base [47], o número esperado de minas entre 10 alvos é próximo de zero.

### 4.5 O que falsificaria a abordagem como um todo

1. **E2-T1 falhar e E7 passar:** o modelo não vence a ASA justamente onde ela é fraca (intrusões pequenas), embora os rótulos não estejam explicados pelo esforço pré-descoberta. A integração de dados não agrega para intrusões na APIP, e a Itá reposiciona a frente para IAC (seção 5) ou para tarefas em que a integração tem valor demonstrado. Um E2 (T2) "não informativo por teto" não conta como falha; um E2 em que o *baseline* empata ou vence nos grupos não saturados conta, e é reportado.
2. **E7 falhar** (o esforço pré-descoberta sozinho localiza os complexos): as métricas retrospectivas de T2 passam a ser reportadas com ponderação por propensão e marcadas como possivelmente contaminadas, e o desenho é refeito com rotulagem por propensão. Com as covariáveis pré-descoberta, essa falha é um resultado informativo; com covariáveis atuais, ela seria garantida por construção.
3. **O teste de campo** der taxa de confirmação nos alvos ≤ taxa nos controles pareados.

A Itá publica o resultado de E1–E9 (incluindo E2-T1 e E7b) qualquer que seja ele, ao lado do desempenho do *baseline* publicado na fase 0.

### 4.6 Plano de 12 meses

| Fase | Meses | Entregáveis | Porta de decisão |
|---|---|---|---|
| 0 — Pré-registro | 0–2 | Este protocolo com hash; polígonos LITO e distâncias entre bordas recalculadas; variograma dos resíduos e decisão N = 4 ou 3; desempenho dos *baselines* B e B′ (ASA, NSS) em G1–G4, T1, T1-fraco e Pratinha I, publicado com o hash; definição de T1-fraco; contagem de estações gravimétricas por célula de 10 km na AOI; digitalização da malha viária IBGE de 1950–70 e datação dos processos DNPM e das descobertas; simulação da taxa de confirmação esperada nos controles; dicionário de canais; parecer jurídico SisCLATEN; enquadramento RBAC nº 100; consulta CNEN sobre pXRF | Protocolo congelado |
| 1 — Acervo | 2–5 | Ingestão de 3069, 3066, Área 1 e 1017; leitura da geração do IGRF usada em cada processamento original e recálculo com o DGRF definitivo; SAD-69 → SIRGAS por realização; sutura GO–MG com mapa de incerteza; gravimetria krigada; GEOQ em clr; OCR do relatório de 1978; ≥ 500 registros LLM auditados | Resíduo de sutura documentado; auditoria de linhagem completa |
| 2 — Sistemas + Prospector | 4–8 | Atributos 3.3.1–3.3.2 (ASA, NSS, tilt sobre a ASA, MVI com campo da época); inversões MVI regionais em conjunto, com as duas direções de Pratinha I como hipóteses; modelos T1/T2; execução de E1–E9, E2-T1 e E7b | Publicação dos resultados; se E2-T1 ou E7 falharem, aplica-se a regra 4.5 |
| 3 — Ciclo | 6–9 | Simulador com operadores diretos da APIP (campo da época, regolito como parâmetro de incômodo); política míope VOI/c em R$ com antecipação adaptativa de dois passos (W₂) como regra de parada; comparação míope com W₂ × POMCPOW em casos sintéticos calibrados; tabela de custos cotados | Escolha das N_a = 10 células-alvo e dos N_c = 10 controles pareados |
| 4 — Campo + Território | 8–12 | Requerimentos (≤ 2.000 ha cada) nas células selecionadas; protocolo comunitário; drone mag + gama via operador Categoria A (geometria); trado com pXRF e laboratório em alvos e controles (confirmação); HVSR onde o Ciclo indicar | Critério do teste prospectivo; decisão AVANÇAR ou DEVOLVER por alvo pela regra única de 3.4.4 |

---

## 5. Segunda frente: argilas iônicas (Poços de Caldas), Quadrilátero Ferrífero e Araçuaí

### 5.1 Argilas iônicas — Poços de Caldas e análogos

**Geologia.**

- O maciço tem mais de 800 km², em estrutura circular provavelmente caldeiriforme [57].
- Litologias: nefelina sienitos, tinguaítos e fonólitos.
- Idades K/Ar de 64–83 Ma (mediana 77 Ma), Rb/Sr de 78,6 ± 6,6 Ma e Ar/Ar em flogopita de ~87 Ma [57].
- Ocorrências: Th–ETR supergênico no Morro do Ferro e bauxitas com gibbsita e caulinita/haloisita [57].

**Dados disponíveis.** Área 14 Poços de Caldas–Varginha–Andrelândia (**GeoSGB 3082**, 2011): 500 m N–S, controle a 10 km, 100 m de altura, 263 km/h, gama a 1,0 s (~73 m entre pontos), GR-820 [16].

**Projetos existentes e divergência de números:**

- ⚠ **Caldeira (Meteoric):**
  - 619 Mt @ 2.538 ppm TREO [51];
  - 1.631 Mt @ 2.317 ppm (corte de 1.000 ppm, anúncio ASX) [52];
  - 1.497 Mt @ 2.359 ppm, com reserva de 103 Mt @ 4.091 ppm (ANM 2026) [3].
  - São atualizações sucessivas, e a data e o corte de cada uma importam.
- **Colossus (Viridis):** 493 Mt @ 2.508 ppm [3].

**[inferência Itá]** A ocupação do maciço por títulos deve ser alta. Isso é verificável no SIGMINE e ainda não foi verificado. A frente de IAC da Itá, portanto, deixa de lado a ideia de "achar outra Caldeira dentro de Poços" e tem três partes:

1. **Usar Poços de Caldas como laboratório de calibração** com dados públicos (gama 3082, MDE) e com os dados publicados dos projetos. A pergunta é se o modelo consegue prever **TREO trocável**, e não TREO total.
2. **Procurar análogos fora de títulos:**
   - granitos tipo A como os da Carina (Aclara, Nova Roma-GO: 1.723 ppm TREO, reserva provável de 165,4 Mt [56]) e os da Faixa Ribeira, onde o Informe Técnico 30 do SGB registra até 9.469,7 ppm TREO em Mandira [142];
   - granitos estaníferos de Goiás com possível sobreposição alcalina cega, como em Serra Verde, onde houve evento de ~540 Ma sobre granito de ~1,8 Ga [54];
   - os alvos dos projetos do SGB PlanGeo MTE054 (Província Estanífera de GO, 2025–27) e MTE056 (argila iônica Centro-Sul da BA e Centro-Norte de MG, 2031–33) [25].
3. **Ajustar o Ciclo a um depósito raso:** gama por drone → HVSR → trado → lixiviação. A variável de decisão é a fração trocável vezes a espessura do saprolito.

**Experimento pré-registrado IAC-1.** Em validação espacial entre prospectos publicados, prever a classe "TREO trocável ≥ 50% do total" a partir de gama, MDE e pedologia. O critério é AUPRC ≥ 2 vezes a prevalência. Se falhar, a frente vira apenas "trado + laboratório guiados por geologia", sem pretensão preditiva de fração iônica.

**Ressalva econômica.** As recuperações por AMSUL variam por elemento: Nd 74% contra Dy 56% [50]. Colossus fica em 59–67% de NdPr e 49–65% de DyTb, conforme a concessão [53]. O alvo de ML deve ser a recuperação *por elemento*, e não um índice agregado.

### 5.2 Quadrilátero Ferrífero (breve)

**Dados.** Área 2 Pitangui–São João del Rei–Ipatinga (2001): 250 m N30W/N30E, controle a 2.500 m, 100 m de altura, 36.385 km² [17].

**Precedente de gradiometria.** Carlos et al. (2011) inverteram 45.798 observações de aerogradiometria numa área de 95 km², com 237.770 prismas e contraste de 0,5 g/cm³, e obtiveram um corpo coerente com os furos [61]. Em Carajás, a Vale comparou Falcon e FTG: SNR de 39–52 dB na componente GNE do Falcon contra 22–34 dB na Txy do FTG [141].

**[inferência Itá]** O QF é brownfield e tem operadoras dominantes. O valor da Itá ali é estreito: mapear o protominério dolomítico de transição Cauê/Gandarela [60] e tratar MnO como penalidade. Não é frente prioritária no primeiro ano.

### 5.3 Araçuaí–Jequitinhonha (breve)

**Contexto.**

- **Produção brasileira de 2025:** 306.514 t de concentrado de espodumênio a 5,50%. ⚠ Para o total de 20.034 t, a tabela da ANM rotula a unidade como Li₂O e o texto como Li [62].
- **Sigma (Grota do Cirilo):** reserva de 77 Mt @ 1,40% Li₂O [63].

**Desenho do modelo:**

- distância ao granito de duas micas como atributo não monotônico, com pico distal [64];
- química mineral (Rb/K em feldspato, Li em mica) como alvo intermediário;
- pouco peso para aerogeofísica, porque o sinal é fraco;
- espectral (mica branca a ~2190 nm; no caso português de Aldeia, cookeíta foi o único mineral de Li identificado espectralmente [129]) e LIBS no campo.

**Prioridade.** A competição no distrito é intensa: a PLS pagou A$ 559,9 milhões pela Latin Resources [148]. Fica como terceira frente.

---

## 6. Riscos e limitações

**Científicos.**

1. **N pequeno.** Seis complexos em quatro grupos independentes não sustentam estatística de desempenho em T2. Cada grupo é reportado separadamente, com o p-valor do nulo de deslocamento do polígono, e nunca uma média com intervalo por *bootstrap* sobre *folds*, que seria pseudorreplicação. O peso estatístico da avaliação fica em T1 (centenas de corpos) e, dentro dele, em T1-fraco.
2. **Rótulos enviesados (não SCAR).** A correção por propensão (3.3.3) depende de covariáveis de esforço pré-descoberta que são só aproximações: cartas históricas têm cobertura e datas irregulares, e processos antigos arquivados podem faltar. E7 testa o problema, mas não o elimina.
3. **Manto de intemperismo (regolito) de 80–250 m** [35]. Gama e geoquímica de superfície veem o topo do perfil. Corpos com topo a centenas de metros (Pratinha I: ~200 m a ~2.700 m, conforme o método [41][42]) estão fora do alcance de qualquer verificação barata.
4. **Não unicidade das inversões.** Profundidade e volume dependem de vínculos. A dispersão é atributo, mas também é limite.
5. **Espectral limitado** no Cerrado e na agricultura. Detecção direta de ETR é hipótese não demonstrada [99][100].
6. **Transferência entre províncias** é arriscada; a evidência publicada vem de cobre pórfiro [67], e a extensão a carbonatitos é inferência da Itá.
7. **Taxa-base:** ~9% dos carbonatitos catalogados têm ou tiveram mina [47], e a taxa para intrusões cegas é provavelmente menor. Mesmo um modelo bom gera sobretudo áreas devolvidas com relatório final negativo.

**De dados e engenharia.**

8. **Metadados de levantamento incertos:** 3069 (linhas de controle), 1017 (tudo), Área 1 (código).
9. **Erros de extração por LLM.** Pontos de mapa têm F1 de 0,35 na melhor competição pública [74]. Mitigação: calibração e auditoria, nunca rótulo positivo automático.
10. **Gravimetria pública esparsa e confundida pelo regolito.** O operador anelar não é computável com as estações regionais na maior parte da AOI e fica fora de E1–E9; o baixo local pode ser efeito do manto de intemperismo. O vetor só será avaliado na fase prospectiva, com levantamento próprio.

**De mercado e regulação.**

11. **Os complexos conhecidos estão ocupados** por CBMM, CMOC, Mosaic, EuroChem e St George [5][36][38][149][150]. O espaço da Itá são as intrusões menores e cegas, os sistemas secundários (tipo Tiros) e o regolito fora de títulos. Esses alvos têm, em média, menor probabilidade de valor.
12. **Regulatório.** O enquadramento de drone próprio no SisCLATEN está em aberto. O RBAC nº 100 (2026) substituiu o RBAC-E nº 94 e o enquadramento de cada campanha na categoria aberta ou específica ainda será feito [116]. Leilões da ANM foram adiados [29]. A vigência das áreas máximas e os valores da tabela de preços da ANM de 2025–26 não foram verificados. O regulamento da Lei 15.506/2026 está pendente [30].
13. **Preço e processamento de ETR.** A economia depende de cadeias de separação fora do controle da Itá. A queda de produção brasileira em 2025 (seja qual for a fonte [3][4]) mostra que ter reserva não basta.
14. **Custos de campo ainda não cotados.** Todo VOI em R$ deste documento descreve a estrutura do cálculo; os valores só existirão depois das cotações.
15. **Lei de Goodhart nos critérios.** Pré-registrar critérios cria incentivo a ajustar o desenho para passar neles. Mitigação: hash do protocolo, *baselines* calculados e publicados antes, regra de teto escrita antes e publicação integral de E1–E9.
16. **Efeito teto e testes triviais.** Critérios que o *baseline* cumpre sozinho, ou nulos aleatórios irrelevantes, dão aparência de rigor sem informação. O método o trata com limiares estreitos, área até capturar, regra de teto, nulo espacial e controles pareados; todo critério novo passa pelo mesmo crivo.

---
## 7. Glossário

1. **Aerolevantamento:** aquisição aérea de dados geofísicos ou de imagem. No Brasil, a exploração comercial exige PJ inscrita no Ministério da Defesa [113].
2. **Alvará de pesquisa:** título da ANM que autoriza a pesquisa mineral. Vale de 1 a 3 anos, com uma prorrogação [130].
3. **AMSUL:** sulfato de amônio, (NH₄)₂SO₄, usado como lixiviante de troca iônica.
4. **APIP:** Província Ígnea do Alto Paranaíba (MG/GO). Magmatismo alcalino-carbonatítico principal do Cretáceo Superior (~90–75 Ma), com algumas intrusões kimberlíticas mais antigas.
5. **ASA (amplitude do sinal analítico):** √(Tₓ²+T_y²+T_z²). Pouco sensível à direção de magnetização, mas não independente dela em 3D [89][90].
6. **ASVI / Ba:** transformações usadas para inverter anomalias sob remanência [44].
7. **AUPRC:** área sob a curva precisão-revocação, adequada a classes raras.
8. **Bastnasita:** (Ce,La)CO₃F, fluorocarbonato de ETR leves, principal minério de Mountain Pass.
9. **Bebedourito:** rocha ultramáfica com diopsídio, flogopita, apatita e perovskita, típica da APIP.
10. **Belief (crença):** distribuição de probabilidade sobre o estado oculto num POMDP.
11. **Bouguer residual:** anomalia Bouguer menos a componente regional (por exemplo, continuação ascendente).
12. **Carbonatito:** rocha ígnea com mais de 50% de carbonatos. Hospeda Nb, ETR e P.
13. **CFEM:** compensação financeira pela exploração mineral.
14. **clr / ilr:** transformações log-razão centrada e isométrica para dados composicionais [97].
15. **CNPMCE:** Cadastro Nacional de Projetos de Minerais Críticos e Estratégicos (Lei 15.506/2026, art. 28) [30].
16. **Continuação ascendente:** filtro que simula a medição a uma altura maior e realça fontes profundas.
17. **CV espacial em blocos:** validação cruzada com partições espacialmente contíguas e zona de exclusão [84][85].
18. **Deep ensemble:** conjunto de redes treinadas de forma independente, usado para estimar incerteza epistêmica [86].
19. **Deconvolução de Euler:** estimativa de posição e profundidade de fonte a partir das derivadas e de um índice estrutural [92].
20. **ECE:** erro esperado de calibração.
21. **eTh / eU:** tório e urânio equivalentes, estimados a partir dos picos de ²⁰⁸Tl e ²¹⁴Bi.
22. **Fenito / fenitização:** halo metassomático alcalino em torno do carbonatito. É um vetor de exploração [47].
23. **Florencita:** CeAl₃(PO₄)₂(OH)₆, fosfato secundário de ETR do grupo da crandallita.
24. **Foscorito:** rocha de magnetita, apatita e olivina ou flogopita, associada a carbonatitos.
25. **Gorceixita:** BaAl₃(PO₄)(PO₃OH)(OH)₆, fosfato do grupo da crandallita comum em lateritas sobre carbonatito.
26. **Guia de utilização:** autorização da ANM para extrair durante a fase de pesquisa [130].
27. **HVSR:** razão espectral horizontal/vertical de ruído sísmico ambiente. Estima a espessura de cobertura [126].
28. **IAC:** *ion-adsorption clay*, ou argila de adsorção iônica.
29. **IGRF / DGRF:** International Geomagnetic Reference Field. A 14ª geração é a usada aqui [108]. Para épocas passadas já revisadas, o modelo é definitivo (DGRF); para épocas recentes e para a variação secular futura, é preditivo.
30. **Kamafugito:** rocha vulcânica ultrapotássica e subsaturada (Grupo Mata da Corda).
31. **Kenopirocloro:** pirocloro com sítio A vacante, rico em Ba, típico do minério residual [34].
32. **Koenigsberger (Q):** razão entre magnetização remanente e induzida. Q < 1 (por exemplo, Pratinha I, Q ≈ 0,53 [41]) indica que a induzida domina.
33. **LCT:** família de pegmatitos com lítio, césio e tântalo [64].
34. **LIBS:** espectroscopia de plasma induzido por laser. Mede Li no campo [124].
35. **LOCO / LOGO:** *leave-one-complex-out* / *leave-one-group-out*. Neste documento, a validação retira sempre um **grupo** espacialmente independente de complexos (G1–G4), com *buffer* (seção 3.3.6).
36. **Micronivelamento:** remoção de resíduos de nivelamento por filtragem direcional [95].
37. **Monazita:** (Ce,La,Nd,Th)PO₄, fosfato de ETR leves. É refratária à lixiviação iônica.
38. **MrVBF:** índice multiescala de planura de fundo de vale [98].
39. **MVI:** inversão do vetor de magnetização, que não presume a direção [94]. Exige o campo indutor da época do voo.
40. **Nelsonito:** rocha de magnetita e apatita da série foscorítica. Hospeda o Nb primário em Catalão [33][35].
41. **NSS (intensidade normalizada da fonte):** atributo calculado dos autovalores do tensor de gradiente magnético, proposto para mitigar o efeito da remanência [151].
41a. **Operador anelar:** atributo da Itá igual ao contraste entre a gravidade residual média num disco e no anel ao redor. Fora dos experimentos retrospectivos por falta de densidade de estações (seção 3.3.2).
42. **Pirocloro:** (Na,Ca)₂Nb₂O₆(OH,F), principal mineral de minério de Nb.
43. **POMDP:** processo de decisão de Markov parcialmente observável [77]. É o modelo do problema; a política usada na primeira fase é a míope (seção 3.4).
44. **POMCPOW:** algoritmo de busca em árvore Monte Carlo para POMDP com espaços contínuos [80].
45. **PU learning:** aprendizado com positivos e não rotulados [81][83].
46. **RTP:** redução ao polo. É instável em baixa latitude e inválida sob remanência desconhecida. Não fornece a direção de magnetização; métodos como o MinMax de Fedi et al. (1994) [152] usam RTPs com direções-tentativa para *estimá-la*.
47. **SAR / SCAR:** hipóteses de seleção dos rótulos positivos: aleatória condicionada a atributos, ou completamente aleatória [83].
48. **SIGMINE:** sistema georreferenciado de processos minerários da ANM [26].
49. **SIRGAS 2000:** referencial geodésico oficial do Brasil [106].
50. **SisCLATEN:** sistema do Ministério da Defesa para autorização de aerolevantamentos [114].
51. **TAH:** taxa anual por hectare, devida durante a pesquisa [130].
52. **Tilt (derivada):** atan(∂f/∂z / |∇ₕf|), um realce de bordas normalizado [91]. Calculada sobre o TMI ou o RTP, depende fortemente da direção de magnetização; neste documento é calculada sobre a ASA ou a NSS (f = |A| ou NSS).
53. **TMI:** intensidade magnética total.
54. **TREO / MREO:** óxidos de ETR totais e óxidos de ETR magnéticos (Nd, Pr, Dy, Tb).
55. **VOI:** valor da informação, isto é, o ganho esperado de utilidade de decisão causado por uma observação, em R$ [79]. Difere do ganho de informação em bits (EIG), que não depende da decisão.
55a. **Área até capturar (S_k):** menor fração da área, em ordem decrescente de escore, que contém uma fração dada do polígono-alvo (seção 3.3.6).
56. **VS:** métrica F1 × (1 − seletividade espacial) para modelos PU [68].

---

## 8. Referências

1. Schodde, R. / MinEx Consulting (2023). *IMARC Presentation, 31 Oct 2023*. https://minexconsulting.com/wp-content/uploads/2023/11/IMARC-Presentation-31-Oct-2023.pdf
2. S&P Global Market Intelligence (2026). *World Exploration Trends 2026*. https://www.spglobal.com/content/dam/spglobal/mi/en/documents/general/World-exploration-trends-2026.pdf
3. ANM (2026). *Brazilian Mineral Summary 2026 – Rare Earths*. https://www.gov.br/anm/en/brazilian-mineral-summary-2026/rare-earths.pdf
4. USGS (2026). *Mineral Commodity Summaries 2026 – Rare Earths*. https://pubs.usgs.gov/periodicals/mcs2026/mcs2026-rare-earths.pdf
5. ANM (2026). *Brazilian Mineral Summary 2026 – Niobium*. https://www.gov.br/anm/en/brazilian-mineral-summary-2026/niobium.pdf
6. SGB. *Levantamentos aerogeofísicos* (síntese). https://rigeo.sgb.gov.br/bitstream/doc/21774/1/2_levantamentos_aerogeofisicos_outubro_ok.pdf
7. Agência Minas (2024). Gratuidade dos dados aerogeofísicos. https://www.agenciaminas.mg.gov.br/news/pdf/123053.pdf
8. Brasil Mineral (2024). SGB disponibiliza projetos aerogeofísicos sobre Minas Gerais. https://brasilmineral.com.br/noticias/sgb-disponibiliza-projetos-aerogeofisicos-sobre-minas-gerais
9. SGB. GeoSGB – Downloads. https://geosgb.sgb.gov.br/downloads.php
10. Gonçalves, H.S. (2024). *Assinatura geofísica para caracterização geológica de corpos alcalinos máficos na região entre Estrela do Sul e Grupiara (MG)*. TCC, UFU. https://repositorio.ufu.br/bitstream/123456789/44513/3/AssinaturaGeof%c3%adsicaCaracteriza%c3%a7%c3%a3o.pdf
11. Pereira, Miquelutti & Santos (2019). 16º CISBGf. https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/16th_CISBGf/duplicados/146720190319013729.pdf
12. Santos, R.P.Z.; Mantovani, M.S.M.; Marangoni, Y.R. (2019). IAG-USP. https://iag.usp.br/sites/default/files/2023-05/Santos%2C%20R.P.Z.%2C%20Mantovani%2C%20M.S.M.%2C%20Marangoni%2C%20Y.R..pdf
13. LASA/CPRM (2005). *Relatório Final – Projeto Faixa Brasília Sul*. https://rigeo.cprm.gov.br/bitstream/doc/10130/4/Relatorio_Final_Brasilia_Sul.pdf
14. Alves, Silva & Silva (2022). *Atlas Aerogeofísico do Estado de Goiás*. SGB. https://rigeo.cprm.gov.br/jspui/bitstream/doc/23325/1/atlas_aerogeofisico_go.pdf
15. Silva, L.G. (2006). Dissertação nº 215, UnB. https://repositorioantigo.bce.unb.br/bitstream/10482/6511/1/Dissertacao_%20Leandro%20Guimaraes%20da%20Silva.pdf
16. *Ciência e Agrotecnologia* – gamaespectrometria aérea no Sul de MG (Área 14). http://www.scielo.br/j/cagro/a/RhTXw4NywKLzBGNnHLngKtz/?lang=en
17. SBGf, 9º CISBGf (Área 2). https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/9th_CISBGf/SBGF091.PDF
18. Costa, I.S.L. (2026). SIMEXMIN 2026 – Projeto Sudeste do Tocantins. https://simexmin.org.br/2026/wp-content/uploads/2026/06/Iago-Sousa-Lima-Costa-15-00-Iago-Souza-SIMEXMIN2026-Costa-2026_v2.pdf
19. SGB. Estações gravimétricas – FeatureServer. https://geoportal.sgb.gov.br/server/rest/services/geofisica/gravimetria/FeatureServer/layers
20. Santos, Marangoni, Chaves & Marotta (2022). New free-air and Bouguer gravity maps of Brazil. *Brazilian Journal of Geophysics* 40. https://www.sbgf.org.br/revista/index.php/rbgf/article/view/2195
21. SGB. About GeoSGB. https://geosgb.sgb.gov.br/geosgb/about_geosgb_en.html
22. SGB (2026). Plataforma de dados geoquímicos. https://rigeo.sgb.gov.br/items/ecf1b89b-bba9-4515-8139-31e60e3a164f/full
23. SGB (2026). Atlas Geoquímico de Minas Gerais. https://rigeo.sgb.gov.br/handle/doc/26117 ; https://agenciagov.ebc.com.br/noticias/202608/atlas-geoquimico-de-minas-gerais-reune-dados-sobre-a-distribuicao-de-elementos-quimicos-no-solo-agua-e-sedimentos-sgb
24. CPRM (2017). *Áreas Kimberlíticas e Diamantíferas de Minas Gerais*. https://rigeo.sgb.gov.br/bitstream/doc/17615/8/irm_areas_kimberliticas_diamantiferas_mg.pdf
25. SGB. *PlanGeo 2026–2035*. https://www.sgb.gov.br/recursos_minerais/media/plangeo_2026-2035_v2.pdf
26. ANM (2026). Mudança no endereço dos dados abertos. https://www.gov.br/anm/pt-br/assuntos/noticias/mudanca-no-endereco-dos-dados-abertos-da-agencia
27. datazoom.amazonia – SIGMINE. https://datazoompuc.r-universe.dev/datazoom.amazonia/doc/SIGMINE.html
28. Diário do Comércio (2026). MG lidera alvarás de ETR. https://diariodocomercio.com.br/?p=657299
29. Diário do Comércio (2026). Leilão de áreas da ANM. https://diariodocomercio.com.br/economia/anm-leilao-areas-minerarias/
30. Brasil. Lei nº 15.506, de 16 de setembro de 2026. https://www.planalto.gov.br/ccivil_03/_ato2023-2026/2026/lei/l15506.htm
31. Gomide, C.S. et al. (2016). *Brazilian Journal of Geology* 46(3). https://scielo.br/j/bjgeo/a/r7GqDMzMpsL7g4KqbRjHLrP/?lang=en
32. Eberhardt, D.B. (2014). Dissertação nº 326, UnB. https://rigeo.sgb.gov.br/bitstream/doc/14697/1/dissertacao_daliane.pdf
33. Cordeiro, P.F.O. (2009). Dissertação nº 253, UnB. https://repositorio.unb.br/bitstream/10482/9020/1/2009_PedroFilipeOliveiraCordeiro.pdf
34. Cordeiro, P.F.O. et al. (2011). The Catalão I niobium deposit. *Ore Geology Reviews* 41:112–121. https://dissem.in/p/24073939/the-catalao-i-niobium-deposit-central-brazil-resources-geology-and-pyrochlore-chemistry
35. Palmieri, M. (2011). Dissertação nº 276, UnB (Morro do Padre, Catalão II). https://repositorio.unb.br/jspui/bitstream/10482/12432/3/2011_MatheusPalmieri.pdf
36. CPRM/SGB (2019). Apresentação sobre nióbio à CME da Câmara. https://www2.camara.leg.br/atividade-legislativa/comissoes/comissoes-permanentes/cme/apresentacoes-em-eventos/2019/09-07-2019-extracao-exploracao-comercio-e-exportacao-do-niobio-pl-4978-2013/6.%20CPRM.pdf
37. Grasso, C.B. (2015). Tese nº 126, UnB. https://repositorio.unb.br/jspui/bitstream/10482/20762/1/2015_CarlaBertuccelliGrasso.pdf
38. SmallCaps (3/3/2026). St George Mining – Araxá MRE. https://new.smallcaps.com.au/article/st-george-mining-increases-araxa-mineral-resource-estimate-to-7091mt-treo
39. Resouro Strategic Metals (11/11/2024). Comunicado ASX – Tiros. https://announcements.asx.com.au/asxpdf/20241111/pdf/06b7gj4t4ttpnx.pdf
40. Pereira, R.S. et al. (2017). YPP diamond source, Coromandel. *Brazilian Journal of Geology* 47(3):383–401. https://scielo.br/j/bjgeo/a/hcnN5sgzc9rHfQVPDL5gVwm/?lang=en
41. Louro, V.H.A. (2013). Dissertação de Mestrado, IAG-USP. https://iag.usp.br/sites/default/files/2023-05/d_vinicius_h_a_louro_corrigida.pdf
42. Louro, V.H.A.; Mantovani, M.S.M. (2010). Modelagem 3D da Anomalia Magnética de Pratinha I (MG). IV SimBGf. https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/IV_SimBGf/Modelagem%203D%20da%20Anomalia%20Magn%c3%a9tica%20de%20Pratinha%20I%20(MG).pdf
43. Zanon dos Santos, R.P. et al. (2013). Catalão II anomaly. 13º CISBGf. https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/13th_CISBGf/session/MINING%20GEOPHYSICS%20EXPLORATION/Gravimetric%20and%20Magnetic%20interpretation%20of%20Catal%C3%A3o%20II%20anomaly%20(GO-Brazil)..pdf
44. Zanon dos Santos, R.P.; Mantovani, M.S.M.; Shukowsky, W. (2011). 12º CISBGf. https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/12th_CISBGf/SBGF_2543.pdf
45. Cordani, R. et al. (2025). Localized low-gravity anomalies associated with carbonatites. 19º CISBGf. https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/19th_CISBGf/QMQ6BQKD7R.pdf
46. Silva, V.A.F.; Ferreira, F.J.F. (2021). Magnetic and radiometric signatures of alkaline rocks and gabbros from the Ponta Grossa Arch, southeastern Paraná Basin, Brazil. *Brazilian Journal of Geology* 51(3). https://doi.org/10.1590/2317-4889202120200051 ; https://www.scielo.br/j/bjgeo/a/nCZBCrB7YSzrVsZcfGZKF4r/
47. Simandl, G.J. (2015). Carbonatites and related exploration targets. BCGS Paper 2015-3:31–37. https://cmscontent.nrs.gov.bc.ca/geoscience/publicationcatalogue/Paper/BCGS_P2015-03-05_Simandl.pdf
48. Australian Mineral Deposits (2025). Mount Weld (fonte secundária). https://australian-mineral-deposits.blogspot.com/2025/06/mount-weld-rare-earth-element-deposit.html
49. Borst, A.M. et al. (2020). Adsorption of rare earth elements in regolith-hosted clay deposits. *Nature Communications*. https://pmc.ncbi.nlm.nih.gov/articles/PMC7463018
50. Investing News / Meteoric (2023). Recuperações em argila iônica na Caldeira. https://investingnews.com/metallurgical-testwork-confirms-outstanding-ionic-clay-recoveries-for-caldeira-ree-project/
51. Stockhead. Meteoric resource update. https://stockhead.com.au/resources/meteorics-outstanding-resource-update-to-improve-caldeira-economics
52. Meteoric Resources. Anúncio ASX – Caldeira. https://wcsecure.weblink.com.au/pdf/MEI/03116166.pdf
53. Mining.com. Viridis – recuperação em Colossus. https://www.mining.com/viridis-claims-world-record-in-rare-earth-recovery-at-colossus/
54. Natural History Museum. Serra Verde lateritic REE. https://nhm.ac.uk/our-science/research/projects/serra-verde-lateritic-ree.html
55. SGB. *Rare Earth Elements – Geoeconomic Profile*. https://p3m.sgb.gov.br/media/estudos_pesquisas_en/ree_geoeconomic_profile.pdf
56. Mining Technology. Carina Rare Earth Project. https://www.mining-technology.com/projects/carina-rare-earth-project-brazil/
57. *Brazilian Journal of Geology* (2023). Maciço Alcalino de Poços de Caldas. https://doi.org/10.1590/2317-4889202320220076
58. Rosière, C.A.; Chemale Jr., F. (~2000). *Geonomos* 8(2):27–43. https://periodicos.ufmg.br/index.php/revistageonomos/article/view/11571/8309
59. IUGS Geological Heritage Site 013 – BIF do QF. https://repositorio.ufmg.br/bitstream/1843/76321/2/PALEOPROTEROZOIC%20BANDED%20IRON.pdfA.pdf
60. Spier, C.A. et al. (2008). *Mineralium Deposita* 43:229–254. https://link.springer.com/doi/10.1007/s00126-007-0157-z
61. Carlos, D.U. et al. (2011). 3D gravity gradient inversion, QF. SEG. https://leouieda.github.io/pdf/seg-carlos-2011.pdf
62. ANM (2026). *Brazilian Mineral Summary 2026 – Lithium*. https://www.gov.br/anm/en/brazilian-mineral-summary-2026/lithium.pdf
63. Mining Technology (2024). Sigma Lithium boosts mineral reserves. https://www.mining-technology.com/news/sigma-lithium-boosts-mineral-reserves
64. Bradley, D.C.; McCauley, A.D.; Stillings, L.M. (2017). LCT pegmatite model. USGS SIR 2010-5070-O. https://pubs.usgs.gov/publication/sir20105070O
65. De Leo, A. et al. Spodumene-rich pegmatites, Eastern Brazilian Pegmatite Province (resumo). https://air.unimi.it/bitstream/2434/1096410/3/Abstract%2bHutton%2bDE%2bLEO%281%29.pdf
66. Lawley, C.J. et al. (2022). *Ore Geology Reviews* 141:104635. https://pubs.usgs.gov/publication/70226879
67. Alfonso, C.P.; Müller, R.D.; Mather, B.; Anthony, M. (2024). Spatio-temporal copper prospectivity in the American Cordillera predicted by positive-unlabeled machine learning. *GSA Bulletin*. https://doi.org/10.1130/B37614.1 (trata de cobre pórfiro, não de carbonatitos)
68. (2025). Recursive annotation – PU para grafita. *Natural Resources Research*. https://link.springer.com/article/10.1007/s11053-025-10510-0
69. Gao, M. et al. (2023). BPUL 3D, Kalatongke. *Natural Resources Research* 32:437–459. https://link.springer.com/article/10.1007/s11053-023-10170-y
70. Daruna, A. et al. (2024). GFM4MPM. arXiv:2406.12756. https://arxiv.org/abs/2406.12756v1
71. Ye, M. et al. QueryPlot. arXiv:2602.17784. https://arxiv.org/html/2602.17784v1
72. Wang, Z.; Zuo, R. (2026). *Geoscientific Model Development* 19:8755–8777. https://gmd.copernicus.org/articles/19/8755/2026/
73. de Bruin, S. et al. (2022). *Ecological Informatics* 69:101665. https://researchonline.jcu.edu.au/94223/1/94223.pdf
74. Goldman, M. et al. (2025). AI for Critical Mineral Assessment Competition. USGS. https://pubs.usgs.gov/publication/70271124
75. DARPA (2025). USGS–DARPA CriticalMAAS. https://www.darpa.mil/news/2025/usgs-ai-mineral-assessment
76. Heaven, R. et al. Unlocking Geological Archives with AI. BGS/NORA. https://nora.nerc.ac.uk/id/eprint/542159/1/Unlocking%20Geological%20Archives%20with%20AI.pdf
77. Mern, J.; Caers, J. (2023). The Intelligent Prospector v1.0. *GMD* 16:289–313. https://gmd.copernicus.org/articles/16/289/2023/
78. Mern, J.; Corso, A.; Burch, D.; House, K.; Caers, J. (2024). Intelligent Prospector v2.0. arXiv:2410.10610. https://arxiv.org/abs/2410.10610
79. Hall, T. et al. (2022). Sequential Value of Information for Subsurface Exploration Drilling. *Natural Resources Research* 31:2413–2434. https://doi.org/10.1007/s11053-022-10078-z
80. Sunberg, Z.; Kochenderfer, M. (2018). Online algorithms for POMDPs with continuous state, action, and observation spaces. ICAPS. https://arxiv.org/abs/1709.06196
81. Elkan, C.; Noto, K. (2008). Learning classifiers from only positive and unlabeled data. KDD. https://doi.org/10.1145/1401890.1401920
82. Mordelet, F.; Vert, J.-P. (2014). A bagging SVM to learn from positive and unlabeled examples. *Pattern Recognition Letters* 37:201–209. https://arxiv.org/abs/1010.0772
83. Bekker, J.; Davis, J. (2020). Learning from positive and unlabeled data: a survey. *Machine Learning* 109:719–760. https://arxiv.org/abs/1811.04820
84. Roberts, D.R. et al. (2017). Cross-validation strategies for data with temporal, spatial, hierarchical, or phylogenetic structure. *Ecography* 40:913–929. https://doi.org/10.1111/ecog.02881
85. Valavi, R. et al. (2019). blockCV. *Methods in Ecology and Evolution* 10:225–232. https://doi.org/10.1111/2041-210X.13107
86. Lakshminarayanan, B.; Pritzel, A.; Blundell, C. (2017). Deep ensembles. arXiv:1612.01474. https://arxiv.org/abs/1612.01474
87. Gal, Y.; Ghahramani, Z. (2016). Dropout as a Bayesian approximation. arXiv:1506.02142. https://arxiv.org/abs/1506.02142
88. Kendall, A.; Gal, Y. (2017). What uncertainties do we need in Bayesian deep learning for computer vision? arXiv:1703.04977. https://arxiv.org/abs/1703.04977
89. Roest, W.R.; Verhoef, J.; Pilkington, M. (1992). Magnetic interpretation using the 3-D analytic signal. *Geophysics* 57:116–125. https://doi.org/10.1190/1.1443174
90. Li, X. (2006). Understanding 3D analytic signal amplitude. *Geophysics* 71(2):L13–L16. https://doi.org/10.1190/1.2184367
91. Miller, H.G.; Singh, V. (1994). Potential field tilt. *Journal of Applied Geophysics* 32:213–217. https://doi.org/10.1016/0926-9851(94)90022-1
92. Reid, A.B. et al. (1990). Magnetic interpretation in three dimensions using Euler deconvolution. *Geophysics* 55:80–91. https://doi.org/10.1190/1.1442774
93. Li, Y.; Oldenburg, D.W. (1996). 3-D inversion of magnetic data. *Geophysics* 61:394–408. https://doi.org/10.1190/1.1443968
94. Ellis, R.G.; de Wet, B.; Macleod, I.N. (2012). Inversion of magnetic data from remanent and induced sources. ASEG Extended Abstracts. https://doi.org/10.1071/ASEG2012ab095
95. Minty, B.R.S. (1991). Simple micro-levelling for aeromagnetic data. *Exploration Geophysics* 22:591–592. https://doi.org/10.1071/EG991591
96. Wilford, J. (2012). A weathering intensity index for the Australian continent using airborne gamma-ray spectrometry and digital terrain analysis. *Geoderma* 183–184:124–142. https://doi.org/10.1016/j.geoderma.2010.12.022
97. Egozcue, J.J. et al. (2003). Isometric logratio transformations for compositional data analysis. *Mathematical Geology* 35:279–300. https://doi.org/10.1023/A:1023818214614
98. Gallant, J.C.; Dowling, T.I. (2003). A multiresolution index of valley bottom flatness. *Water Resources Research* 39(12):1347. https://doi.org/10.1029/2002WR001426
99. Neave, D.A. et al. (2016). On the feasibility of imaging carbonatite-hosted rare earth element deposits using remote sensing. *Economic Geology* 111:641–665. https://doi.org/10.2113/econgeo.111.3.641
100. Asadzadeh, S.; Koellner, N.; Chabrillat, S. (2024). EnMAP – Nd em Mountain Pass. *Scientific Reports*. https://pmc.ncbi.nlm.nih.gov/articles/PMC11377752/
101. van der Werff, H.; van der Meer, F. (2015). Sentinel-2 e óxidos de ferro. *Remote Sensing* 7:12635. https://www.mdpi.com/2072-4292/7/10/12635
102. NASA Earthdata. ASTER SWIR anomaly. https://www.earthdata.nasa.gov/data/alerts-outages/aster-swir-anomaly
103. ASI (2022). Política comercial PRISMA. https://www.asi.it/en/2022/04/the-prisma-hyperspectral-mission-opens-up-to-commercial-exploitation-of-products/
104. Copernicus DEM GLO-30. https://dataspace.copernicus.eu/explore-data/data-collections/copernicus-contributing-missions/collections-description/COP-DEM
105. MapBiomas Coleção 10 (Google Earth Engine). https://developers.google.com/earth-engine/datasets/catalog/projects_mapbiomas-public_assets_brazil_lulc_v1
106. IBGE (2005). Resolução R.PR 01/2005. https://anda.ibge.gov.br/images/inde/rpr_01_25fev2005.pdf
107. IBGE. ProGriD. https://www.ibge.gov.br/geociencias/informacoes-sobre-posicionamento-geodesico/servicos-para-posicionamento-geodesico/16312-progrid.html
108. IAGA (2024). IGRF-14 coefficients. https://doi.org/10.5281/zenodo.14012302 ; cálculo via ppigrf 2.2.0: https://pypi.org/project/ppigrf/
109. W3C (2013). PROV-O: The PROV Ontology. https://www.w3.org/TR/prov-o/
110. KoBold Metals. Science. https://www.koboldmetals.com/science/
111. [Número reservado: referência retirada; ver Apêndice A.]
112. [Número reservado: referência retirada; ver Apêndice A.]
113. Ministério da Defesa. Aerolevantamento. https://www.gov.br/defesa/pt-br/assuntos/aerolevantamento
114. gov.br. Obter autorização para realizar aerolevantamentos. https://www.gov.br/pt-br/servicos/obter-autorizacao-para-realizar-aerolevantamentos
115. Ministério da Defesa (2026). Relação de empresas de aerolevantamento – Categoria A (31/05/2026). https://www.gov.br/defesa/pt-br/assuntos/aerolevantamento/arquivos/2026/relacao-de-empresas-de-aerolevantamento-categoria-a-31_05_2026.pdf
116. ANAC (2026). RBAC nº 100, Emenda nº 00 – Requisitos para operação de aeronaves não tripuladas (Resolução nº 805, de 15/06/2026; substitui o RBAC-E nº 94). https://pergamum.anac.gov.br/arquivos/RBAC100EMD00.pdf
117. CNEN. Norma NN 6.07 – Perfilagem de poços. https://www.gov.br/cnen/pt-br/acesso-rapido/normas/grupo-6/grupo6-nrm607.pdf
118. Geometrics. MagArrow. https://www.geometrics.com/product/magarrow/
119. GEM Systems. UAV magnetometers. https://www.gemsys.ca/uav-magnetometers/
120. BNC/Medusa. MS series datasheet. https://www.berkeleynucleonics.com/docs/bnc-medusa-ms-series-datasheet.html
121. Geomatrix. RS-700. https://www.geomatrix.co.uk/test-product/rs700/
122. HySpex. Mjolnir VS-620. https://app-neo-hyspex-backend01-stag.azurewebsites.net/hyspex-products/hyspex-mjolnir/hyspex-mjolnir-vs-620
123. Evident. Vanta Max. https://ims.evidentscientific.com/en/products/xrf-analyzers/vanta-max
124. SciAps. Z-901. https://www.sciaps.com/products/libs/z-901
125. SBGf, 19º CISBGf. LIBS × XRF em minério de ferro (Geotek/Vale). https://sbgf.org.br/mysbgf/eventos/expanded_abstracts/19th_CISBGf/WPZ594RAV4.pdf
126. BGS. Passive seismic surveying – Tromino. https://www.bgs.ac.uk/geology-projects/geophysical-tomography/technologies/tromino/
127. EGUsphere (2026). egusphere-2026-4378 – UAV-HTEM-5M e revisão de TEM por drone. https://egusphere.copernicus.org/preprints/2026/egusphere-2026-4378/egusphere-2026-4378.pdf
128. *Minerals* 14(11):1163 (2024). Geofísica e ETR, Fazenda Buriti (GO). https://mdpi.com/2075-163X/14/11/1163
129. Teodoro, A.C. et al. (2023). *Minerals* 13(7):961 – pegmatito de Aldeia. https://www.mdpi.com/2075-163X/13/7/961
130. Brasil. Decreto nº 9.406, de 12 de junho de 2018. https://legis.senado.leg.br/norma/27399206/publicacao/27399219
131. DNPM. Portaria nº 155, de 12 de maio de 2016 (art. 42). https://www.contabeis.com.br/legislacao/961068/portaria-dnpm-155-2016/
132. gov.br. Obter autorização de pesquisa mineral. https://www.gov.br/pt-br/servicos/obter-autorizacao-de-pesquisa-mineral
133. MMA. CNUC – shapefile ago/2025. https://dados.mma.gov.br/dataset/44b6dc8a-dc82-4a84-8d95-1b0da7c85dac/resource/6ba9a557-87e8-4882-acb7-b3e0f0ea192d/download/shp_cnuc_2025_08.zip
134. FUNAI. Geoprocessamento e mapas. https://www.gov.br/funai/pt-br/atuacao/terras-indigenas/geoprocessamento-e-mapas
135. IBGE (2022). Territórios Quilombolas Oficialmente Delimitados. https://metadadosgeo.ibge.gov.br/geonetwork_ibge/srv/api/records/2dfb5757-255c-4b13-8d65-cbca4d23e5a1
136. ANA. BHO 2017 1:50.000. https://metadados.snirh.gov.br/geonetwork/srv/api/records/4fd91f0d-f34f-4fca-a961-c2dcb3e0446e
137. SIGA-GO. Sítios Arqueológicos CNSA/IPHAN. https://siga.meioambiente.go.gov.br/catalogue/csw_to_extra_format/4d7a207a-04af-11ed-a3e9-005056829b53/S%C3%ADtios%20Arqueol%C3%B3gicos%20-%20CNSA%20IPHAN.html
138. Brasil. Lei nº 9.985, de 18 de julho de 2000 (SNUC). https://www.planalto.gov.br/ccivil_03/leis/l9985.htm
139. Brasil. Constituição Federal de 1988, art. 231. https://www.planalto.gov.br/ccivil_03/constituicao/constituicao.htm
140. Brasil. Decreto nº 10.088, de 5 de novembro de 2019 (consolida a Convenção OIT 169). https://www.planalto.gov.br/ccivil_03/_ato2019-2022/2019/decreto/d10088.htm
141. Galbiatti, H. et al. (2011). 3D-FTG × Falcon em Carajás. *Revista Brasileira de Geofísica* 29(4). https://sbgf.org.br/revista/index.php/rbgf/article/download/82/23
142. SGB (2026). Informe Técnico nº 30 – ETR em regolitos de granitos tipo A da Faixa Ribeira. Cópia hospedada por terceiro: https://reporterbrasil.org.br/wp-content/uploads/2026/07/informe_tecnico_30_210526_v4.pdf ⚠ Handle no RIGeo não localizado em dez/2026; será substituído pelo RIGeo antes da publicação.
143. IBGE. BDiA – pedologia e geomorfologia. https://www.ibge.gov.br/geociencias/informacoes-ambientais/pedologia/23382-banco-de-informacoes-ambientais.html
144. Codemge. Geologia e mineração (dados aerogeofísicos de MG). https://codemge.com.br/geologia-e-mineracao/
145. IBGE. Estações gravimétricas (ref. 30/09/2021). https://metadadosgeo.ibge.gov.br/geonetwork_ibge/srv/api/records/280c8816-da93-4fa5-8e83-e56b42d2c3ec
146. [Número reservado: referência retirada; ver Apêndice A.]
147. Guarino et al. (2026). Química mineral do kimberlito Limeira I. GFZ Data Services. https://doi.org/10.5880/fidgeo.2026.027
148. Kitco (2024). Pilbara Minerals to acquire Latin Resources. https://www.kitco.com/news/off-the-wire/2024-08-15/pilbara-minerals-acquire-latin-resources-369-million
149. MiningDataOnline. Tapira Mine (Mosaic). https://miningdataonline.com/property/1513/Tapira-Mine.aspx
150. Fertilizer International / CRU (2022). Serra do Salitre project profile. https://www.bcinsight.crugroup.com/2022/03/31/serra-do-salitre-project-profile/ (anterior à inauguração; ver [156])
151. Pilkington, M.; Beiki, M. (2013). Mitigating remanent magnetization effects in magnetic data using the normalized source strength. *Geophysics* 78(3):J25. https://doi.org/10.1190/geo2012-0225.1
152. Fedi, M.; Florio, G.; Rapolla, A. (1994). A method to estimate the total magnetization direction from a distortion analysis of magnetic anomalies. *Geophysical Prospecting* 42. https://doi.org/10.1111/j.1365-2478.1994.tb00209.x
153. Bekker, J.; Davis, J. (2018). Estimating the class prior in positive and unlabeled data through decision tree induction. AAAI-18. https://ojs.aaai.org/index.php/AAAI/article/view/11715
154. Bekker, J. et al. (2018). Learning from positive and unlabeled data under the selected at random assumption. PMLR 94 (LIDTA 2018). https://proceedings.mlr.press/v94/bekker18a.html ; arXiv:1808.08755
155. USGS (2026). *Mineral Commodity Summaries 2026 – Niobium (Columbium)*. https://pubs.usgs.gov/periodicals/mcs2026/mcs2026-niobium.pdf
156. Agência Gov (13/03/2024). Inauguração do complexo mínero-industrial da EuroChem em Serra do Salitre (MG). https://agenciagov.ebc.com.br/noticias/202403/201co-brasil-sera-um-pais-imbativel201d-diz-lula-na-inauguracao-do-complexo-mineroindustrial-da-eurochem
157. MME / SGB (25/09/2024). *Estado da arte do conhecimento geológico* (apresentação, F.V. Silveira). https://www.gov.br/mme/pt-br/assuntos/noticias/4.ConhecimentoGeolgico.pdf
158. Cescon Barrieu (2024). ANM atualiza valores de TAH, multas e emolumentos (Resolução ANM nº 150/2024). https://cesconbarrieu.com.br/anm-atualiza-valores-de-tah-multas-e-emolumentos/ (fonte secundária; o texto oficial da resolução prevalece)
159. ANM. Resolução nº 196, de 25 de fevereiro de 2025 (atualiza emolumentos, TAH e multas a partir de 01/03/2025; anexos não lidos). https://www.lex.com.br/resolucao-anm-no-196-de-25-de-fevereiro-de-2025/
160. Atlas Público (2026). ANAC aprova RBAC 100 e atualiza normas para drones civis. https://atlaspublico.com.br/noticias/anac-aprova-rbac-100-e-atualiza-normas-para-drones-civis-57807
161. Agência Gov (26/08/2026). Novas regras para drones reforçam segurança e orientam pilotos. https://agenciagov.ebc.com.br/noticias/202608/novas-regras-para-drones-reforcam-seguranca-e-orientam-pilotos-sobre-como-operar-no-brasil-1

*Observação sobre cálculos próprios.* Os valores de IGRF da seção 3.1.2 e as diferenças de F entre épocas foram calculados com os coeficientes IGRF-14 [108], via `ppigrf` 2.2.0, a 0,8 km de altitude. As distâncias entre complexos (seção 3.3.6) são geodésicas (haversine, R = 6.371 km) entre coordenadas aproximadas de centro do inventário da Itá e serão recalculadas entre bordas de polígonos LITO. Os ângulos entre direções de magnetização e o campo indutor (seção 3.3.1) e a inclinação resultante máxima para Q = 0,53 (seção 4.3) são geometria vetorial sobre os valores citados. Os p-valores do teste de Fisher (seção 4.4) foram calculados com `scipy.stats.fisher_exact`, unilateral. A AOI, o fator de escala UTM, o custo por km² derivado de [18], o custo por descoberta derivado de [1] e a TAH para 2.000 ha são aritmética da Itá sobre números citados. Nenhum deles é resultado de modelo.

---

## Apêndice A — Registro de revisão (v1.0 → v1.1, dezembro de 2026)

A v1.1 responde a uma revisão técnica independente (geologia, geofísica e aprendizado de máquina). Cada linha abaixo diz o que mudou, onde e por quê. Itens da revisão que tratam só do site ou do Atlas, e não deste documento, não estão aqui.

v1.1.1 — voz institucional

v1.1.2 — regra de parada com antecipação adaptativa de dois passos (motivada pelo exemplo da nota 'Escolher o próximo dado')

v1.1.3 — corpo do documento sem histórico de versões; o que a v1.0 dizia fica só neste apêndice. Terminologia: a espessura de 80–250 m é de manto de intemperismo (regolito); "laterita" fica reservada ao horizonte superior. Feições de Nd unificadas em ~740/~800 nm (744/802 nm em laboratório). Registro do que saiu do corpo:

- 3.1.2: a v1.0 falava em "tendência regional de centenas de nT" para o erro de época (o efeito real é −75 a −95 nT, quase constante) e trazia uma linha "Araxá 2011,5" sem levantamento correspondente na APIP.
- 3.1.4: a v1.0 dizia que Catalão ficava "a poucos quilômetros" da sobreposição 3066/3069, o que não está demonstrado.
- 3.2.1: a v1.0 dava "120 a 75 Ma" para o magmatismo, sem separar kimberlitos antigos de carbonatitos, e tratava Salitre como "projeto com conclusão prevista para 2024" [150].
- 3.3.1: a v1.0 chamava a magnetização de Tapira de "quase oposta" (o ângulo é ~143° com o campo de 2005,5), dizia que "nenhum atributo depende da direção" incluindo a tilt sobre o campo total, e usava só o segundo valor de Pratinha I, sem o ⚠.
- 3.3.2: a v1.0 apresentava o operador anelar como o vetor mais promissor e, ao mesmo tempo, excluía do experimento os dados capazes de calculá-lo; explicava Araxá por compensação de densidade do manto, contra a física do regolito poroso.
- 3.3.3: a v1.0 usava distância a estradas atuais, processos SIGMINE não datados e densidade de afloramentos na propensão, o que fazia o E7 falhar por construção.
- 3.3.4: a v1.0 citava Alfonso et al. como se o trabalho tratasse de carbonatitos.
- 3.3.6: a v1.0 tratava os seis complexos como seis *folds* independentes (LOCO) e usava um nulo binomial com p = 0,02; o limiar de 2% era o critério principal.
- 3.4.1–3.4.4: a v1.0 misturava modelo (POMDP) e política; a primeira versão da antecipação usava pares fixos; havia duas regras de abandono concorrentes.
- 3.4.3: a v1.0 citava custo de sondagem por metro de uma empresa estrangeira a partir de ensaio de investidor (fonte retirada; referências [111], [112] e [146] ficaram como números reservados).
- 3.5.3: a v1.0 descrevia as classes do RBAC-E nº 94 a partir de um guia jornalístico (Olhar Digital, 2025), substituído pelo RBAC nº 100 [116].
- 4.4: a v1.0 exigia "≥ 5 p.p. em A_k(2%)" no E2, usava Serra Negra no E3, sorteava 5 controles "entre os 50% inferiores" e pedia "≥ 3 vezes a taxa dos controles" no teste de campo; com covariáveis atuais, o E7 falhava por construção.
- 6 e Observação final: a v1.0 tinha efeito teto em E1, E2, E7 e no teste de campo; a probabilidade binomial do E1 foi retirada.

**Desenho experimental (itens críticos da revisão)**

| # | Onde | O que mudou | Por quê |
|---|---|---|---|
| 1 | 3.3.6, 4.4, 6 | LOCO de 6 complexos virou LOGO de **4 grupos** espacialmente independentes: {Catalão I, II}, {Serra Negra, Salitre I–III}, {Araxá}, {Tapira}, com tabela de distâncias [cálculo Itá] e regra de agrupamento pré-registrada (inclusive a fusão de Araxá e Tapira se o variograma exigir *buffer* > ~21 km, N = 3). Critérios "≥ 4 de 6" viraram "≥ 3 de 4". Retirado o *bootstrap* sobre *folds* | Catalão I–II a 11,6 km, Salitre I–II a 9,0 km e Serra Negra–Salitre II a 12,2 km: com *buffer* de 15 km, não havia 6 *folds* independentes, e o *bootstrap* seria pseudorreplicação |
| 2 | 3.3.6, 4.4 | Nova métrica principal "área até capturar" S_k(50%); limiares estreitos de 0,25% e 0,5% da AOI; desempenho do *baseline* (ASA e NSS) calculado e publicado com o hash antes de qualquer treino; regra de teto (grupo saturado se o *baseline* estiver a menos de 2× do ranqueamento perfeito); E2 declarado "não informativo por teto" quando for o caso; novo **E2-T1** em intrusões pequenas (< 100 nT), que passa a ser o teste decisivo; E3 trocado de Serra Negra (caso mais fácil) para os complexos pequenos; E5 (Pratinha I) separado em verificação de sanidade e teste real de incerteza | A ASA sozinha provavelmente já cumpria o E1 da v1.0, e o E2 ("≥ 5 p.p. em A_k(2%)") falharia por teto, publicando "o ML não agrega" por artefato de métrica |
| 3 | 3.3.6, 4.4, Observação final | Retirada a conta binomial (p = 0,02, P(≥ 4/6) ≈ 2 × 10⁻⁶) e a frase de que o critério "não seria atingido por acaso". Novo nulo por deslocamento rígido do polígono sobre o mesmo mapa de escore | p = 0,02 é a chance de um ponto, não de 50% de um polígono, e o ranqueamento aleatório é um adversário irrelevante |
| 4 | 3.3.3, 4.4 (E7, E7b), 4.5 | Propensão de rotulagem passou a usar só covariáveis **anteriores à descoberta** (malha viária das cartas IBGE de 1950–70; processos DNPM com data anterior à descoberta de cada complexo; datas de descoberta com fonte), com ajuste excluindo *buffers*; afloramento e levantamentos de detalhe saíram da propensão; novo E7b com a propensão atual como controle de causalidade reversa; regra 4.5 reescrita | Estradas, cidades e processos atuais cresceram por causa das minas, e a densidade de afloramento mede geologia: o E7 da v1.0 falhava por construção e invalidava o experimento inteiro |
| 5 | 4.4 (teste de campo), 4.6 | Controles pareados 1:1 por propensão (ASA regional, unidade LITO, Mata da Corda, uso do solo, regolito, acesso), N_c de 5 para 10; confirmação por observável independente do escore (geoquímica de trado acima do p95 da unidade, ou baixo gravimétrico corrigido do regolito); magnetometria de drone só para geometria; taxa esperada nos controles simulada e publicada antes; critério por teste exato de Fisher, com o poder estatístico explicitado [cálculo Itá] | O teste da v1.0 confirmava magnetometria com magnetometria, contra controles magneticamente quietos, com "5× o ruído" e "eTh > 2× a mediana" cumpridos por diques, kamafugitos, solos magnéticos e couraça ferruginosa |
| 6 | 4.4 (E8), 3.3.6 | ECE sob PU passou a exigir estimativa prévia do *prior* de classe (TIcE ou c de Elkan & Noto) e a ser calculado só nas intrusões rotuladas, contra probabilidades corrigidas | Sem *prior* de classe, a calibração em PU não é identificável; tratar não rotulados como negativos enviesa o ECE |

**Física e geologia**

| # | Onde | O que mudou | Por quê |
|---|---|---|---|
| 7 | 1, 3.3.1, 3.3.5, 4.4 (E4), 7 | Tilt passou a ser calculada sobre a ASA ou sobre a NSS; NSS (Pilkington & Beiki, 2013) adicionada como atributo e *baseline*; a "decisão de projeto" virou "atributos pouco sensíveis à direção, com resíduo testado no E4"; Euler ganhou ressalva de sensibilidade à remanência; glossário de tilt e ASA corrigido | Tilt sobre TMI/RTP depende fortemente da direção de magnetização; a v1.0 a listava como independente |
| 8 | 3.1.2, 3.1.4, 1, 4.6 | Seção de IGRF reescrita: levantamentos da APIP de 2001 a 2005–06 (2011 é só Poços de Caldas, fora da APIP); linha "Araxá 2011,5" retirada; efeito de 6 anos de época corrigido para deslocamento quase constante de −75 a −95 nT com variação de ~20 nT em ~300 km [cálculo Itá, `ppigrf`]; registrado que os XYZ do SGB já trazem `IGRF`/`MAGIGRF`; benefício reformulado como DGRF definitivo no lugar do IGRF preditivo e campo da época na modelagem direta e no MVI | A v1.0 falava em "tendência regional de centenas de nT" e apresentava a etapa como diferencial |
| 9 | 3.3.2, 3.1.8, 3.2.1, 3.3.5, 4.4, 6 | Operador anelar retirado de E1–E9 e dos *baselines* retrospectivos, restrito à fase prospectiva com levantamento próprio; limite de densidade de estações declarado; espessura e densidade do regolito modeladas como parâmetro de incômodo; hipótese de Araxá trocada por duas alternativas fisicamente consistentes; Cordani et al. (2025) qualificado como resumo expandido com amostra selecionada | Discos de 1–2 km não têm suporte com estações regionais; laterita porosa produz baixo sozinha; a explicação da v1.0 para Araxá contrariava essa física |
| 10 | 3.2.1, 3.2.2, 7 | Idades: complexos de ~90–75 Ma (Cretáceo Superior), com idades de até ~120 Ma (Cretáceo Inferior) atribuídas a intrusões kimberlíticas mais antigas | 120 Ma é Aptiano; os complexos datados ficam entre ~77 e ~97 Ma |
| 11 | 3.3.1 | Tapira: ângulo de ~143° com o campo indutor [cálculo Itá] no lugar de "quase oposta"; Salitre I-NW a ~141°; "magnetização total, após RTP" substituído pelo método efetivo (MinMax de RTP iterativa, Fedi et al., 1994, em Louro, 2013) | A RTP não fornece direção; ela é a ferramenta de busca do método |
| 12 | 3.3.1, 4.3, 3.3.7, 7 | Pratinha I: as duas direções publicadas (+25,6°/−35,2° em Louro & Mantovani, 2010; −5,0°/−40,9° em Louro, 2013, depois de inversão de sinal de +30,4°) registradas com ⚠; incoerência com Q ≈ 0,53 explicitada (inclinação resultante máxima ~+2° [cálculo Itá]); divergência de susceptibilidade com ⚠; as duas direções entram como hipóteses; "a remanência é a regra" matizado (Pratinha I é Q < 1) | A v1.0 usava uma direção sem ⚠, contra a regra editorial, e afirmava remanência dominante ao lado de um caso de Q < 1 |
| 13 | 3.2.4 | Formação Cauê (2.520–2.420 Ma) situada na passagem Neoarqueano–Paleoproterozoico | 2.520 Ma é Neoarqueano |
| 14 | 3.1.2 | Campo indutor de referência para visualização e simulação explicitado (I ≈ −29°, época dos voos) | Evitar valores como I −22° em materiais derivados |

**Taxa-base, fontes e dados**

| # | Onde | O que mudou | Por quê |
|---|---|---|---|
| 15 | 1, 3.2.1, 3.3.4, 3.4.1, 6 | Simandl reenquadrado: "~9% dos carbonatitos catalogados têm ou tiveram mina" como *prior* inicial que provavelmente superestima a taxa de intrusões cegas, com sensibilidade a valores menores; Salitre atualizado para "em operação desde março de 2024 (EuroChem)" [156]: 5 de 6 complexos e 4 de 4 grupos com mina; T3 corrigido | Frequência entre catalogados não é probabilidade de um novo; [150] era de 2022 |
| 16 | 3.3.4, 6, ref. 67 | Alfonso et al. (2024) citado como trabalho de cobre pórfiro, com a extensão a carbonatitos marcada como inferência Itá | A referência não trata de carbonatitos |
| 17 | 3.4.1, 3.4.3, 3.5.2, refs. 111, 112 | Retiradas a afirmação de desempenho da KoBold baseada em reportagem e os custos de sondagem baseados em ensaio de investidor; sondagem passou a "a cotar" | Fontes não primárias para números |
| 18 | 3.5.3, 3.4.3, 6, refs. 116, 160, 161 | Seção de drones reescrita para o RBAC nº 100 (Resolução ANAC nº 805, de 15/06/2026), que substituiu o RBAC-E nº 94: categorias aberta, específica e certificada, cadastro, exame teórico, seguro, transição até 16/06/2028. Guia jornalístico substituído pelo texto da ANAC | A fonte da v1.0 era secundária, e a norma mudou em 2026 |
| 19 | 3.4.3, refs. 158, 159 | TAH preenchida: R$ 4,53/ha (1ª vigência) e R$ 6,48/ha (prorrogação), Resolução ANM nº 150/2024, com ⚠ de que a Resolução nº 196/2025 atualizou a tabela e seus valores não foram lidos | A v1.0 dizia "valor não obtido" para um número publicado pela ANM |
| 20 | ref. 46, 3.2.1 | Autoria identificada (Silva & Ferreira, 2021) e a afirmação sobre ausência de correlação restrita ao perfil de Barra do Itapirapuã, como na fonte | Referência sem autoria e afirmação mais ampla que a fonte |
| 21 | 4.2, ref. 146 | Referência sem autoria (gravimetria de Araxá) retirada; a exclusão do dado de detalhe continua, sem depender dela | Fonte sem autoria não vai a público |
| 22 | 4.2 | Parâmetros do 3069 marcados como vindos de fontes secundárias (TCC e resumos), a substituir pelo relatório final | Um TCC não deve ser a fonte de especificações de levantamento |
| 23 | ref. 142 | Informe Técnico 30 marcado como cópia de terceiro, com ⚠ e pendência de handle no RIGeo | Fonte oficial deve vir do repositório oficial |
| 24 | 1, 2.3, ref. 157 | Cobertura "~92% do embasamento" substituída por "~90% dos escudos cristalinos" (MME/SGB, 25/09/2024) | Fonte vaga; o documento exato diz ~90% |
| 25 | 1, 2.2, ref. 155 | Nióbio: "~93–94%" (ANM 94,0%; USGS ~93%); "toda" a produção virou "quase toda", com Pitinga como exceção | Divergência entre fontes e exceção conhecida |
| 26 | 1, 2.1 | Custo por descoberta: explicitado que os períodos (1975–2005, 2011–2020) não coincidem com os da contagem, e conciliado com o cálculo Itá | A v1.0 dizia "para o mesmo intervalo" |
| 27 | 2.2 | Queda de alvarás de ETR apresentada com duas leituras (normalização pós-corrida de 2023–24, mais provável, e concentração da geração de alvos) | A v1.0 tirava uma conclusão que os dados não sustentam |
| 28 | 3.1.4 | "Catalão a poucos quilômetros da costura" substituído pela distância ao limite sul do 3066 (~55 km [cálculo Itá]) e pela pendência de medir sobre os polígonos de voo | Afirmação não demonstrada |
| 29 | 3.1.3, cabeçalho | "SGB" para Sistema Geodésico Brasileiro escrito por extenso; regra de siglas no cabeçalho | A sigla SGB designa o Serviço Geológico no resto do documento |

**Ciclo**

| # | Onde | O que mudou | Por quê |
|---|---|---|---|
| 30 | 1, 3.4.1, 3.4.2, 3.4.4, 3.5.1, 4.6, 7 | Separados o modelo (POMDP) e a política usada (míope, VOI/c); POMCPOW só em simulação; tudo em R$, com EIG em bits só como diagnóstico; verificação de pares contra parada prematura; **uma só regra de decisão** (VOI > c, depois terminal pelo sinal de E[V \| b]); o limiar de 0,02 virou salvaguarda de auditoria que não decide; sequenciamento de sensores subordinado à mesma regra | A v1.0 rotulava como POMDP uma política míope, misturava unidades e tinha duas regras de abandono concorrentes |

**Território e redação**

| # | Onde | O que mudou | Por quê |
|---|---|---|---|
| 31 | 3.6.2, 3.6.5 | Consulta prévia, livre e informada descrita como dever do Estado (OIT 169, Decreto 10.088/2019), com respeito aos protocolos autônomos; quilombolas como povos tribais; "povos tradicionais" retirado como categoria da OIT 169 | Uma empresa não conduz consulta prévia |
| 32 | cabeçalho, 1, 2.3, 3.1.6, 3.2.3 | Autoria "Itá" (sem "Diretoria Científica"); presente do indicativo restrito ao desenho do método; o que não existe passou ao futuro ou a "foi desenhado para" | Coerência com o estágio real da empresa |
| 33 | vários | Cortados aforismos do tipo "X não é Y" e auto-elogios ("de forma honesta", "Um 'não' documentado é produto", "alvo que não pode ser licenciado não é alvo", "Não falta dado", "Isso não é defeito") e substituídos por enunciados com conteúdo | Padrão retórico apontado como genérico pela revisão |

**Pendências abertas depois da v1.1**

- Valores da tabela de preços da ANM vigentes em 2025–26 (Resolução nº 196/2025 e eventual atualização de 2026): TAH, emolumento e multa.
- Handle oficial do Informe Técnico nº 30 no RIGeo.
- Relatório final do 3069 (Área 7), para substituir as fontes secundárias dos parâmetros de voo e resolver a divergência das linhas de controle.
- Fonte primária nominal para as idades kimberlíticas de ~120 Ma na APIP.
- Geração do IGRF usada no processamento original de cada levantamento, para quantificar a diferença para o DGRF.
- Polígonos LITO dos complexos, para recalcular as distâncias entre bordas e confirmar a separação Araxá–Tapira.
- Contagem de estações gravimétricas por célula na AOI (o FeatureServer do SGB não foi consultado nesta revisão).
- Enquadramento das campanhas de drone na categoria aberta ou específica do RBAC nº 100, com o operador Categoria A; reconferência das exigências DECEA e ANATEL.
- Datas de descoberta dos complexos, com fonte, para a propensão pré-descoberta.
