# Arquitetura

Antes, algumas definições:
- Simulador: este programa em si
- Sistema: sistema óptico, podendo ser IMDD ou coerente digital
- Parâmetro: parâmetro é qualquer variável que descreve algo dentro do sistema. Esse algo pode ser um componente, uma grandeza física, o tipo do sistema, etc. Qualquer coisa pode ser um parâmetro se você for corajoso o suficiente, por exemplo:
  - o comprimento da fibra é um parâmetro,
  - o tipo do sistema é um parâmetro,
  - o transmissor é um parâmetro,

entre outros. 

Essa não é a melhor forma de usar parâmetros. O ideal é que o parâmetro seja a última unidade de definição dentro de um sistema. A partir dela você deriva os outros parâmetros para cima (parâmetros físicos descrevem o sistema, subsistema, dispositivo, componente), e não o contrário, como fizemos aqui, definindo os parâmetros pra baixo (parâmetros de sistema, subsistema, dispositivo, componente definem a física).
Vamos ver alguns diagramas e entender como esses parâmetros funcionam.

## Diagramas

### Derivação de parâmetros: Configuração

Nesse simulador, os parâmetros descem de cima para baixo na etapa de configuração. Os parâmetros também podem subir, mas isso só ocorrerá nas etapas de validação. Os diagramas dessa seção consideram que os parâmetros só descem.
Por exemplo, se eu quero definir um ser vivo do gênero Ursus, podemos fazer isso de duas formas:
Primeiro definimos o reino (Animalia), depois o filo (Chordata), depois a classe (Mammalia), depois a ordem (Carnivora), depois a família (Ursidae) e, por fim, o gênero (Ursus). Os parâmetros caem, porque os parâmetros de cima fazem com que os parâmetros de baixo reduzam o seu escopo cada vez mais. Se, em alguma etapa, essas informações não baterem (defini o reino como Plantae, por exemplo), quer dizer que: ou eu não quero definir um ser no reino Animalia (e por consequência, errei todas as outras definições), ou eu só errei o nome do reino.
Seguindo o princípio de que não podemos assumir nada, temos um conflito. A existência desse conflito faz com que todas as outras definições, por mais específicas que fossem, não servissem de nada. Aliás, o próprio excesso de definições pode ter causado o erro, porque a probabilidade de errar em pelo menos uma das definições é maior conforme o número de definições aumenta.
O que eu poderia ter feito era simplesmente definir o gênero Ursus, que carrega todo o resto dos outros parâmetros (reino Animalia, filo Chordata, classe Mammalia, ordem Carnivora, família Ursidae) junto dele. Nesse formato, os parâmetros vão de baixo (escopo menor) pra cima (escopo maior).
Apesar disso, esse simulador utiliza a primeira arquitetura. Uma próxima versão vai utilizar a segunda arquitetura. A seguir, o diagrama dos parâmetros principais do simulador:

```mermaid
flowchart TD
    simulacao["Simulação"] --> taxa_amostragem["Taxa de amostragem"]
    simulacao --> janela["Janela de simulação"]
    sistema["Sistema"] --> n_canais["Número de canais"]
    n_canais --> canal1["Canal 1"]
    n_canais --> canal2["Canal 2"]
    n_canais --> canalN["Canal N"]
    canal1 --> imdd["IMDD"]
    imdd --> modulacao["Tipo de modulação"]
    modulacao --> direta["Modulação direta"]
    modulacao --> externa["Modulação externa"]
    imdd --> formato_imdd["Formato de modulação"]
    formato_imdd --> ook["OOK"]
    formato_imdd --> pam4["PAM4"]
    canal1 --> dcs["DCS"]
    canal1 --> seed["Seed"]
    dcs --> pol["Polarização"]
    pol --> sp["SP"]
    pol --> dp["DP"]
    dcs --> formato_dcs["Formato de modulação"]
    formato_dcs --> bpsk["BPSK"]
    formato_dcs --> qpsk["QPSK"]
    formato_dcs --> qam16["16QAM"]
    formato_dcs --> qam64["64QAM"]
    canal1 --> taxa_simbolos["Taxa de símbolos"]
```

### Derivação de parâmetros: Validação

Na validação, os parâmetros sobem. Aqui, após a derivação ocorrida na configuração, podem ocorrer dois cenários:
- Conflito: quando dois valores coexistem para um mesmo parâmetro, e não podemos assumir qual está incorreto, surge um conflito que só o usuário poderá afirmar qual dos valores está correto,
- Suposição: quando só um valor existe, ele é assumido como correto. Valores padrão também entram nesse cenário, pois são derivados sempre quando precisamos de uma configuração vazia, e essa configuração não foi dada. Nesses casos, podemos avisar o usuário, mas isso não se encaixaria como conflito. Mais detalhes da validação estão em 'simcopy/validation'.

### Derivação de parâmetros: Execução

Quando consideramos os processos que executam a simulação (transmissão, propagação pela fibra, recepção) a sequência anda em um sentido só. Os parâmetros continuam descendo do mesmo modo, mas eles não sobem, pois já está tudo montado:

```mermaid
flowchart TD
    simulacao(["Simulação"]) --> taxa_amostragem(["Taxa de amostragem"])
    simulacao --> janela(["Janela de simulação"])
    sistema(["Sistema"]) --> n_canais(["Número de canais"])
    sistema --> freq_central(["Frequência central"])
    sistema --> par_fibra(["Parâmetros da fibra"])
    n_canais --> canal1(["Canal 1"])
    n_canais --> canais(["Canal 2 ... Canal N"])

    canal1 --> seed(["Seed"])
    canal1 --> taxa_simbolos(["Taxa de símbolos"])
    canal1 --> freq_nominal(["Frequência nominal"])
    canal1 --> imdd(["IMDD"])
    canal1 --> dcs(["DCS"])
    canal1 --> par_laser(["Potência e largura de linha do laser"])
    canal1 --> par_mzm(["Perda de inserção e razão de extinção do MZM"])
    imdd --> formato(["Formato de modulação"])
    dcs --> formato
    dcs --> pol(["Polarização: SP ou DP"])

    subgraph tx["Transmissor"]
        bits["Geração de bits"] --> simbolos["Geração de símbolos"]
        simbolos --> pulso["Formatação de pulso (sinal elétrico)"]
        pulso --> eo["Conversão eletro-óptica"]
        eo -->|"IMDD"| direta["Modulação Direta"]
        eo -->|"IMDD ou DCS"| externa["Modulação externa"]
        direta --> potencia["Controle de potência"]
        externa --> potencia
    end

    janela --> bits
    seed --> bits
    formato --> simbolos
    pol --> bits
    taxa_simbolos --> pulso
    taxa_amostragem --> pulso
    par_laser --> eo
    par_mzm --> externa

    potencia --> mux["Multiplexador"]
    canais --> mux
    freq_nominal --> mux
    freq_central --> mux

    subgraph enlace["Enlace"]
        ssfm["Propagação na fibra (SSFM)"] --> edfa["Amplificador (EDFA)"]
        edfa -->|"próximo span"| ssfm
    end

    mux --> ssfm
    par_fibra --> ssfm

    subgraph rx["Receptor"]
        par_rx(["Parâmetros de recuperação do sinal"])
        demux["Demultiplexador"] --> fotodiodo["Fotodiodo"]
        demux --> hibrida["Híbrida 90°"]
        lo["Oscilador local"] --> hibrida
        hibrida --> balanceados["Fotodetectores balanceados"]
        balanceados --> dsp["DSP"]
        balanceados -->|"DSP cego"| adc["ADC"]
        adc --> dsp
        fotodiodo --> medida["Decisão e medida (BER, SNR)"]
        dsp --> medida
        par_rx --> fotodiodo
        par_rx --> dsp
    end

    edfa --> demux
    canal1 --> par_rx
    imdd --> fotodiodo
    dcs --> hibrida
    freq_nominal --> demux
    freq_nominal --> lo
    pol --> hibrida
    taxa_simbolos --> fotodiodo
    taxa_simbolos --> adc
    formato --> dsp
    formato --> medida
```

## Pastas

Cada pasta do simulador tem uma função, e só pode usar as que estão abaixo dela. Por exemplo, um cálculo da pasta 'kernels' não sabe qual sistema está sendo simulado. Estão organizadas da seguinte forma:
- 'core': o sinal, a grade de tempo e o sorteio dos ruídos. É a base, e não depende de nenhuma outra pasta,
- 'config': as classes de configuração do sistema e da simulação, a leitura dos arquivos e os parâmetros derivados,
- 'validation': as regras que conferem se a configuração pode ser simulada,
- 'kernels': as equações. Entram vetores e números, e saem vetores e números,
- 'components': os dispositivos (laser, fibra, fotodetector, etc.). Cada um guarda a sua configuração e chama os cálculos da pasta 'kernels',
- 'pipelines': monta os componentes na ordem certa, roda a simulação e mede o resultado.

```mermaid
flowchart TD
    pipelines["pipelines"] --> components["components"]
    pipelines --> validation["validation"]
    components --> kernels["kernels"]
    components --> config["config"]
    validation --> config
    kernels --> core["core"]
    config --> core
```

As setas mostram a dependência entre as pastas. Fora das pastas ficam 'analysis.py' (espectro, chirp e diagrama de olho), 'plotting.py' (gráficos) e 'cli.py' (linha de comando). 

Nenhum componente desenha gráficos. 
Você pode consultar o README de cada pasta para compreender seu funcionamento de forma mais detalhada.

## Decisões

Aqui estão as decisões tomadas no início do projeto, que foram importantes para a arquitetura do simulador, e como elas ficaram no código. O ponto de partida foi o [DigitalCoherentSystemSimulator](https://github.com/gbozelli/DigitalCoherentSystemSimulator), onde estão os notebooks e o código original, com os erros que encontramos neles.

### Sinal

O sinal é complexo (real e imaginário), possuindo uma propriedade de domínio, que especifica se ele é elétrico ou óptico. A alternativa descartada era ele ser um vetor real de 4 unidades (fibração de Hopf), e não possuir a definição de domínio. O uso de quatérnios também foi considerado.
Um sinal pode ter uma ou duas polarizações, e isso define a dimensão do vetor que descreve o sinal no domínio do tempo: dimensão 1 para 1 polarização e dimensão 2 para duas polarizações.
O tamanho do sinal depende de sua classificação. Se um sinal tem N amostras simuladas, seu tamanho será:
- para elétrico ou óptico de uma polarização, N,
- para elétrico ou óptico de duas polarizações, 2N,
- para digitais, número de símbolos * número de amostras por símbolo do DSP, em cada polarização.

Todo sinal possui sua classificação. Não há como criar o sinal sem definir o seu tipo. 
Mas o mesmo sinal pode representar múltiplas representações numéricas de si mesmo.

### Sistema

O sistema pode ou não ser: 
- WDM (se for, libera múltiplos canais),
- IMDD ou DCS.

A taxa de amostragem e a janela são da simulação, e não do sistema. O mesmo sistema pode ser simulado com configurações diferentes.
A simulação possui uma janela (tempo total de simulação) no domínio temporal, necessária devido a possíveis conflitos entre parâmetros (como o número total de símbolos simulados e a taxa de bits de um canal). 
O intervalo de tempo entre amostras do sinal é derivado da taxa de amostragem da simulação. Se a taxa de amostragem for pequena demais para a banda ocupada pelos canais (o que causa aliasing), a validação não deixa simular, e sugere uma taxa suficientemente grande para atender ao critério de Nyquist.
As modulações disponíveis são OOK e PAM4 para o IMDD, e BPSK, QPSK (o mesmo que 4QAM), 16QAM e 64QAM para o DCS. O 32QAM fica de fora da configuração até existir o mapeamento dele.
A taxa de amostragem é um múltiplo inteiro da taxa de símbolos de cada canal.
No IMDD, o sinal elétrico é complexo, mas com parte imaginária nula. No DCS, a parte real é I(t) e a parte imaginária é Q(t).
IMDD sempre é de polarização única.
Transmissores, enlace e receptores dependem diretamente da escolha do sistema.

### Canal

Os parâmetros dos canais servem para o transmissor, o enlace, e o receptor através dos parâmetros definidos no primeiro diagrama.
Todo dispositivo é um processo: recebe um ou mais sinais, e devolve outro. A configuração de cada um fica em uma `dataclass`, e não muda durante a simulação.

### Transmissor

Para o laser, utilizamos o modelo de Rate Equations (para modulação direta) e o modelo quase-monocromático (para modulação externa).
Na modulação externa, o laser emite uma onda contínua, e só o modulador muda a luz. Por isso o modelo quase-monocromático é suficiente.
No IMDD, o pulso elétrico é NRZ, e pode passar por um filtro de Bessel. No DCS, o pulso é um cosseno levantado, ou a raiz dele, com o filtro casado no receptor.

### Enlace 

O enlace precisa da definição de polarização. A PMD (Polarization Mode Dispersion) não existia no ponto de partida, e a rotação de polarização de lá não estava correta: uma rotação só não alcançava a esfera de Poincaré inteira, e dependia do passo numérico. Aqui as duas foram refeitas. O diagrama não explicita essas condicionais de derivação entre parâmetros.
As equações de Manakov são usadas para cálculos que envolvem uma ou duas polarizações.
Para o cálculo da PMD, o sinal precisa ter as duas polarizações. Nos sistemas montados isso sempre acontece, pois os lasers já emitem as duas, mesmo que só uma carregue informação. Se a fibra for usada sozinha com uma polarização, ela roda sem PMD e avisa o usuário.
Atenuação, dispersão cromática, PMD, efeitos não lineares (efeito Kerr, não simulamos Brillouin e Raman pois não afetam muito nos nossos casos) são considerados.
O único amplificador é o EDFA.

### Demais partes do simulador

Canais, dispositivos, e outros parâmetros do simulador derivam das definições dadas acima, ou seja, quanto mais acima um parâmetro está na simulação, maior é a chance de que ele vai ditar parâmetros abaixo dele. É uma definição de parâmetros em cascata.

### Classes principais

Essas são as classes que guardam as decisões acima, resumidas:

```python
class Domain(Enum):
    ELECTRICAL = "electrical"
    OPTICAL = "optical"

class Signal:                # sinal elétrico ou óptico, na grade da simulação ou numa própria
    samples: np.ndarray      # (1, N) ou (2, N), complexo, N = grid.n_samples
    grid: TimeGrid           # taxa de amostragem e número de amostras
    domain: Domain
    geometry: SignalGeometry # símbolos, bits e amostras por símbolo, polarizações
    symbol_rate: float | None  # None no campo agregado depois do mux
    reference_offset: float  # referência da envoltória em relação ao centro da banda
    resolution_bits: int | None  # bits do ADC
    channel_id: int | None

class SystemConfig:          # o que é simulado
    channels: tuple[IMDDChannel | CoherentChannel, ...]
    link: LinkConfig         # fibras e amplificadores
    center_frequency: float
    channel_spacing: float
    mux: MuxConfig

class SimulationConfig:      # como é simulado
    sampling_rate: float
    simulation_window: float
    root_seed: int           # seed dos ruídos

class Block(Protocol):       # todo componente
    def __call__(self, x, ctx): ...
```

### Plano de implementação

A ideia é montar o simulador aos poucos, acrescentando uma peça por vez. Por exemplo, se ligarmos o laser, a fibra e o fotodetector de uma vez e a saída vier errada, não dá pra saber qual dos três errou. Se o laser já foi testado sozinho, o erro só pode estar no que entrou depois.
Por isso, cada etapa só usa o que já foi conferido na etapa anterior, e, em todas elas monitoramos a entrada e a saída de cada componente.

#### Componentes isolados

Antes de montar qualquer sistema, cada componente é testado sozinho. Primeiro escrevemos a equação, e depois zeramos os termos dela para ver um efeito por vez:
- fibra: atenuação, dispersão cromática, PMD e efeito Kerr, cada um isolado, e depois todos juntos,
- laser: entra um pulso quadrado de corrente e sai uma potência, para diferentes correntes de injeção,
- moduladores: entra uma onda contínua e uma tensão, e sai a onda modulada,
- amplificador (EDFA): como o ruído é agregado, e qual é a SNR na entrada e na saída,
- fotodetector: entra uma potência óptica e sai uma corrente com ruído,
- mux e demux: os canais são juntados e depois separados de novo.

Os componentes passivos também podem ser testados sozinhos. Na híbrida 90°, por exemplo, entram dois campos e saem quatro, e a potência total precisa ser a mesma.

#### IMDD

Começamos pelo IMDD porque nele só a intensidade da luz carrega informação. O receptor é só um fotodetector, e não há fase para recuperar.
A potência de cada canal deve ficar abaixo de 5 mW, pois acima disso o efeito Brillouin aparece em fibras longas. Como não simulamos esse efeito, o simulador só avisa o usuário.
As etapas são:
1. criar a sequência pseudoaleatória de bits e converter para sinal elétrico. Aqui não se usa Nyquist, e sim um filtro de Bessel,
2. laser: colocar o sinal elétrico na entrada e ver a saída óptica (modulação direta),
3. laser - fibra: ver o que a fibra faz com o sinal óptico, ainda sem o fotodetector,
4. laser - fibra - fotodetector: agora o sinal volta a ser elétrico, e já podemos decidir os bits e calcular a BER, que é a melhor métrica para analisarmos,
5. laser de onda contínua - MZM - fibra - fotodetector: a modulação passa a ser externa, e continua assim nas próximas etapas,
6. colocar duas fibras ao invés de uma (SMF e DCF). A DCF é uma fibra comum com outros parâmetros, e a dispersão dela cancela a dispersão da SMF,
7. colocar um amplificador depois da DCF, para recuperar a potência perdida nas duas fibras,
8. múltiplos spans: repetir o conjunto SMF - DCF - amplificador e ver o ruído se acumular,
9. múltiplos canais: mux e demux, com todos os canais compartilhando o mesmo enlace.

#### DCS

No DCS a fase também carrega informação, e o fotodetector só enxerga potência. As primeiras etapas servem para ver esse problema acontecer, e depois resolvê-lo:
1. laser - MZM: começamos com BPSK, em que a modulação é só em amplitude e só existe I(t),
2. laser - modulador IQ - fotodetector: agora existem I(t) e Q(t). Se os dois são binários, a potência é a mesma em todos os símbolos, e o fotodetector vê uma constante. A informação existe, mas não conseguimos recuperar a fase,
3. colocar um segundo laser (oscilador local) depois do modulador, antes do fotodetector: o batimento entre os dois lasers traz a fase para a corrente, mas misturada com a potência de cada um,
4. colocar a híbrida 90° e os fotodetectores balanceados: as potências se cancelam, sobra só o batimento, e conseguimos recuperar I(t) e Q(t).

Até aqui o sistema é ideal: sem fibra e com o oscilador local igual ao laser do transmissor. As próximas etapas tiram essas facilidades, e o DSP passa a ser necessário:

5. colocar a fibra e o amplificador, com a dispersão compensada no DSP em vez da DCF,
6. usar um oscilador local independente: ele tem outra frequência e outra fase, e o DSP precisa recuperar as duas,
7. usar duas polarizações: a fibra mistura as duas, e o DSP precisa separá-las,
8. aumentar o formato de modulação (16QAM e 64QAM),
9. usar o DSP cego, que não conhece os símbolos transmitidos, como em um receptor real,
10. múltiplos canais, do mesmo jeito que no IMDD.

Cada etapa está em um notebook: 01 a 06 para os componentes isolados, 07 para o IMDD e 08 a 10 para o DCS.
