# Config

## Variáveis declaradas e derivadas

As variáveis de configuração podem ser declaradas ou derivadas. A diferença entre elas está em quem fornece o valor, no nosso caso, o usuário ou o código.
Variáveis declaradas são escritas pelo usuário no arquivo de configuração, ou assumem o valor padrão da classe. Ficam em 'components.py', 'channel.py', 'link.py', 'system.py' e 'simulation.py', e podem ser de dois tipos:
- não-aninhadas: valor simples, como o espaçamento entre canais, a taxa de símbolos ou o comprimento da fibra,
- aninhadas: uma configuração dentro de outra, com suas próprias variáveis, como o transmissor e o receptor dentro do canal, ou o laser dentro do transmissor.
Uma variável aninhada continua sendo declarada. O rolloff, por exemplo, está dentro do transmissor, mas quem escreve o seu valor é o usuário. Aninhar diz onde a variável está, e não de onde vem o seu valor.
Variáveis derivadas são calculadas pelo código a partir de outras variáveis, e o usuário nunca as escreve. Também podem ser de dois tipos:
- intraclasse: dependem só da própria classe e das configurações aninhadas nela. Por exemplo, o comprimento de onda central, a frequência de cada canal.
- interclasse: dependem de classes diferentes, geralmente do sistema e da simulação ao mesmo tempo. Por exemplo, as amostras por símbolo, que dependem da taxa de amostragem e da taxa de símbolos do canal, e o β₂ da fibra, que depende da frequência central do sistema.
As derivadas interclasse ficam em 'resolve.py'. Se ficassem nas classes do sistema, o sistema precisaria conhecer todos os parâmetros da simulação, e vice-versa. Além disso, como as classes guardam só o que foi declarado, quando uma variável muda (o comprimento da fibra numa varredura, por exemplo) as derivadas são recalculadas, e nenhuma fica desatualizada.
A única exceção é a taxa de amostragem: ela é interclasse, pois depende das taxas de símbolos dos canais e das amostras por símbolo, mas é calculada em 'io.py' e guardada na configuração da simulação. As amostras por símbolo do arquivo valem para o canal mais rápido, e o número de símbolos para o canal mais lento; os outros canais ficam com mais amostras por símbolo ou com mais símbolos, e a ordem dos canais não muda nada.

## io.py

Carregamento do arquivo de configurações do sistema.
Toda a simulação é carregada a partir de um conjunto de variáveis, que aqui chamamos de variáveis de configuração. Como as configurações podem ser derivadas de outras, o sistema é construído de acordo com o seguinte diagrama:

```mermaid
flowchart TD
    arquivo[/"arquivo YAML ou JSON"/] -->|io.py| sistema & simulacao

    subgraph declaradas["Declaradas (system.py e simulation.py)"]
        simulacao["Simulação<br/>número de símbolos, amostras por símbolo,<br/>seed da raiz, SSFM, ruídos"]
        sistema["Sistema<br/>frequência central, espaçamento entre canais"]
        sistema --> mux["Multiplexador"]
        sistema --> enlace["Enlace<br/>booster"]
        enlace --> span["Span"]
        span --> fibra["Fibra<br/>birrefringência"]
        span --> amp["Amplificador"]
        sistema --> canal["Canal (IMDD ou DCS)<br/>taxa de símbolos, formato, polarização,<br/>potência de lançamento, seed"]
        canal --> tx["Transmissor<br/>laser, modulador, driver"]
        canal --> rx["Receptor<br/>LO, fotodiodo, ADC, DSP, filtro óptico"]
    end

    subgraph intra["Derivadas intraclasse (na própria classe)"]
        lambda["comprimento de onda central"]
        offsets["frequência de cada canal"]
        vetorial["enlace escalar ou vetorial"]
    end

    subgraph inter["Derivadas interclasse (resolve.py)"]
        grade["grade<br/>número de amostras"]
        rcanal["por canal<br/>amostras por símbolo, número de símbolos,<br/>símbolos descartados"]
        rfibra["por fibra<br/>β₂, β₃, γ, α, comprimento efetivo"]
        rlaser["laser de equações de taxa<br/>tempo de vida dos fótons, limiar, eficiência"]
    end

    sistema -.-> lambda & offsets
    canal -.->|polarização| vetorial

    canal -.->|taxa de símbolos do 1º canal| simulacao
    simulacao -.-> grade & rcanal
    canal -.-> rcanal
    offsets -.-> rcanal
    fibra -.-> rfibra
    sistema -.->|frequência central| rfibra & rlaser
    tx -.-> rlaser
    rfibra -.-> rcanal
```

Faz sentido estrutrar essas configurações em um único arquivo. Arquivos descritivos (.json e .yaml) são geralmente utilizados nessas aplicações, pois são arquivos que podem conter as descrições de cada variável em uma espécie de 'árvore', realizando configurações em cascata.
A montagem do sistema não ocorre ao mesmo tempo que o seu carregamento e descrição. Por exemplo, se descobríssemos uma configuração incorreta no meio da montagem da simulação, todo o resto já montado seria perdido. Por conta disso, é mais fácil isolar as configurações em estruturas de dados, e a parte da montagem da simulação é feita depois dessas checagens, como fazemos aqui.
O carregamento de configurações ocorre da seguinte forma:
- carrega os canais, cada um já com as configurações de tx e rx,
- carrega os spans do enlace (fibras e amplificador),
- carrega as configurações do sistema (frequência central, espaçamento, mux),
- carrega as configurações da simulação.
Carregamos de forma crescente, assim as camadas superiores da simulação já sabem exatamente o que esperar das camadas inferiores, pois o sistema precisa receber os canais e o enlace já prontos, e a simulação precisa da taxa de símbolos dos canais.
Cada valor padrão está escrito num lugar só: na classe da configuração. 'io.py' passa à classe só as chaves que estão no arquivo (`_pick`), e o que falta fica com o padrão da classe. Um arquivo mínimo, só com o que é obrigatório, dá as mesmas configurações que as classes criadas sem argumentos. A única conversão é a da PMD, que o arquivo dá em ps/√km e a classe guarda em s/√m (`core.units.pmd_ps_sqrt_km_to_si`).
Uma chave desconhecida é recusada em vez de descartada, em todos os níveis do canal, IMDD e coerente: `rolof: 0.3` dá erro, e não deixa o rolloff padrão valer em silêncio.
As combinações entre variáveis são verificadas depois, em 'validation/rules.py'.

## simulation.py

Declaração de parâmetros globais da simulaçãoque dependem só da própria classe. Incluem:
- 'Seed' da raiz
- Margem da banda
- Presença (ou não) do ruído
- Cálculo (ou não) da MI e da GMI nos canais coerentes ('mutual_information')
- Configurações da SSFM (Cálculo da propagação da luz na fibra): passo máximo, fase não linear máxima por passo e, opcional, a tolerância do método do erro local ('ssfm_local_error'), que troca o critério da fase pelo do erro de cada passo
- Precisão do campo na fibra ('precision'): "double" (padrão, complex128) ou "single" (complex64, mais rápida; ver 'kernels/README.md', seção ssfm.py)
- Onde rodam a fibra e os filtros na FFT ('device'): "cpu" (padrão) ou "gpu", que pede o CuPy (`pip install -e ".[gpu]"`) e uma GPU NVIDIA. Na GPU vão a fibra, os filtros elétricos (acionamento, modulador, fotodetectores), os filtros ópticos do mux e do demux, a compensação da dispersão, o filtro casado e a reamostragem do ADC
- FFT da fibra no processador ('fft'): "numpy" (padrão) ou "mkl", que pede o mkl_fft (`pip install -e ".[mkl]"`) e muda o resultado no arredondamento (ver 'core/README.md'). Na GPU, não é usada
- Canais medidos ('measured_channels'): os índices dos canais que são recebidos e medidos, por exemplo `[2]`; sem a chave, todos. Os outros canais continuam a ser transmitidos e a passar pela fibra
- Threads ('threads'): quantos estágios independentes rodam ao mesmo tempo, como os receptores dos canais, e se as duas polarizações da FFT da fibra vão em threads separadas; sem a chave, uma por núcleo, e 1 roda em sequência. O resultado não muda (ver 'pipelines/README.md')
- Margem da banda se simulação

Obs: a taxa de amostragem e a janela de simulação são a exceção, pois são as únicas variáveis de simulação derivadas. Isso foi uma escolha de projeto, pois assim a realização da simulação fica mais automática.

## Classes do sistema

Declaração das configurações do sistema que dependem só da própria classe.
As configurações ocorrem em cascata: o sistema embarca os canais e o enlace, o canal embarca o transmissor e o receptor, e estes embarcam os componentes. As classes ficam em quatro arquivos, um por assunto, e são só classes de dados.

### components.py

Configurações dos componentes:
- lasers: `CWLaserConfig` (onda contínua) e `RateEquationLaserConfig` (modulação direta, pelas equações de taxa),
- moduladores: `MZMConfig` (IMDD, com `vpi` e `vbias`), `IQMZMConfig` (cada MZM do modulador IQ, sempre no nulo) e `IQImpairments`,
- fotodiodo (`PhotodiodeConfig`) e ADC (`ADCConfig`),
- divisor e combinador de feixe por polarização (`PolarizationBeamConfig`, com ângulo, razão de extinção e perda de inserção), nas chaves `pbs` do receptor e `pbc` do transmissor coerentes. O padrão é ideal,
- filtros: `ElectricalFilterConfig` (driver do IMDD) e `OpticalFilterConfig` (demux e mux). O filtro elétrico é sempre de Bessel,
- DSP do receptor coerente (`DSPConfig`).

### channel.py

Configurações de canal:
- tipo: IMDD (`IMDDChannel`) ou DCS (`CoherentChannel`),
- formatos de modulação (`Modulation`, `IMDD_FORMATS` e `DCS_FORMATS`),
- polarização (`Pol`),
- taxa de símbolos,
- potência de lançamento,
- índice do canal,
- 'seed' da sequência de bits.

Dentro do canal ficam o transmissor (`IMDDTransmitter`, com modulação direta ou externa, e `CoherentTransmitter`) e o receptor (`IMDDReceiver` e `CoherentReceiver`), que embarcam os componentes.

### link.py

Configurações do enlace: fibra (`FiberConfig`) e birrefringência (`BirefringenceConfig`), amplificador (`AmplifierConfig`), vão (`SpanConfig`, uma fibra e o amplificador depois dela), enlace (`LinkConfig`, os vãos e o booster) e multiplexador (`MuxConfig`).

### system.py

Configurações de sistema (`SystemConfig`):
- frequência central,
- espaçamento entre canais,
- configurações do multiplexador,
- canais e enlace.

O 'system.py' reexporta as classes dos outros três arquivos, para que os imports antigos (`from simcopy.config.system import ...`) continuem valendo por um tempo. O código do simcopy já importa de cada arquivo.
O `ConfigError` fica em 'errors.py', que não importa nada, para que os quatro arquivos possam usá-lo sem import circular. O 'system.py' também o reexporta.

## levels.py

Tudo nas classes de configuração chega pelo arquivo, mas nem tudo convém à interface. Cada campo leva um nível em `metadata["nivel"]`, dado pelas funções `basic`, `advanced` e `development`, que fazem o mesmo que `field` e guardam o nível:
- básico: o que muda em todo cenário, como a potência, a taxa de símbolos, o formato, o comprimento da fibra, o ganho e a figura de ruído do amplificador,
- avançado: o modelo de cada componente, como o rolloff, a banda e a ordem dos filtros, os desequilíbrios IQ, o oscilador local e as iterações do DSP,
- desenvolvimento: só pelo arquivo, como o DSP com os símbolos conhecidos, a pré-distorção, a separação por Stokes, as chaves de ruído e os passos do SSFM.

Nada é apagado: o arquivo aceita os três níveis. `level(classe, campo)` devolve o nível de um campo, e `fields_up_to(classe, nível)` os campos que a interface mostra até aquele nível, na ordem da classe. Os campos que guardam outra configuração (o transmissor dentro do canal, por exemplo) também têm nível, o da seção que a interface abre. O `driver = None` do IMDD (NRZ sem filtro) não tem nível próprio: o campo é avançado, e o `None` só vem pelo arquivo.

## resolve.py

Resolve algumas configurações derivadas que dependem tanto de configurações do sistema quando da simulação, ou seja, configurações entre classes, por isso não podem ser calculadas nos arquivos acima. Incluem:
- Grade (número de amostras)
- Canal (frequência, amostras por símbolo, número de símbolos e símbolos descartados)
- Fibra (β₂, β₃, γ, α em Np e comprimento efetivo.)
- Laser (tempo de vida dos fótons, limiar, eficiência)