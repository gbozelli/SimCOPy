# Config

## Variáveis declaradas e derivadas

As variáveis de configuração podem ser declaradas ou derivadas. A diferença entre elas está em quem fornece o valor, no nosso caso, o usuário ou o código.
Variáveis declaradas são escritas pelo usuário no arquivo de configuração, ou assumem o valor padrão da classe. Ficam em 'system.py' e 'simulation.py', e podem ser de dois tipos:
- não-aninhadas: valor simples, como o espaçamento entre canais, a taxa de símbolos ou o comprimento da fibra,
- aninhadas: uma configuração dentro de outra, com suas próprias variáveis, como o transmissor e o receptor dentro do canal, ou o laser dentro do transmissor.
Uma variável aninhada continua sendo declarada. O rolloff, por exemplo, está dentro do transmissor, mas quem escreve o seu valor é o usuário. Aninhar diz onde a variável está, e não de onde vem o seu valor.
Variáveis derivadas são calculadas pelo código a partir de outras variáveis, e o usuário nunca as escreve. Também podem ser de dois tipos:
- intraclasse: dependem só da própria classe e das configurações aninhadas nela. Por exemplo, o comprimento de onda central, a frequência de cada canal.
- interclasse: dependem de classes diferentes, geralmente do sistema e da simulação ao mesmo tempo. Por exemplo, as amostras por símbolo, que dependem da taxa de amostragem e da taxa de símbolos do canal, e o β₂ da fibra, que depende da frequência central do sistema.
As derivadas interclasse ficam em 'resolve.py'. Se ficassem em 'system.py', o sistema precisaria conhecer todos os parâmetros da simulação, e vice-versa. Além disso, como as classes guardam só o que foi declarado, quando uma variável muda (o comprimento da fibra numa varredura, por exemplo) as derivadas são recalculadas, e nenhuma fica desatualizada.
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
As combinações entre variáveis são verificadas depois, em 'validation/rules.py'.

## simulation.py

Declaração de parâmetros globais da simulaçãoque dependem só da própria classe. Incluem:
- 'Seed' da raiz
- Margem da banda
- Presença (ou não) do ruído
- Configurações da SSFM (Cálculo da propagação da luz na fibra): passo máximo, fase não linear máxima por passo e, opcional, a tolerância do método do erro local ('ssfm_local_error'), que troca o critério da fase pelo do erro de cada passo
- Margem da banda se simulação

Obs: a taxa de amostragem e a janela de simulação são a exceção, pois são as únicas variáveis de simulação derivadas. Isso foi uma escolha de projeto, pois assim a realização da simulação fica mais automática.

## system.py

Declaração das configurações do sistema que dependem só da própria classe. 
As configurações ocorrem em cascata. Aqui configuramos o sistema que será simulado, que embarca todo o resto das configurações, seguindo o diagrama denotado acima.

Configurações de sistema:
- Frequência central
- Espaçamento entre canais
- Configurações do multiplexador

Configurações derivadas do sistema:
- Configurações do canal
- Configurações da fibra

Configurações de canal:
- Tipo: IMDD/DCS
- Formatos de modulação
- Polarização
- Taxa de símbolos
- Potência de lançamento
- Índice do canal
- 'Seed' da sequência de bits

Configurações derivadas do canal:
-  Configurações do transmissor
-  Configurações do receptor

As configurações de componentes são derivadas a partir das configurações derivadas do canal, denotadas acima.

## resolve.py

Resolve algumas configurações derivadas que dependem tanto de configurações do sistema quando da simulação, ou seja, configurações entre classes, por isso não podem ser calculadas nos arquivos acima. Incluem:
- Grade (número de amostras)
- Canal (frequência, amostras por símbolo, número de símbolos e símbolos descartados)
- Fibra (β₂, β₃, γ, α em Np e comprimento efetivo.)
- Laser (tempo de vida dos fótons, limiar, eficiência)