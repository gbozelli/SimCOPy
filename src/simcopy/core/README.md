## Core

'Core' é a pasta que tem as funcionalidades centrais do SimCOPy, utilizadas na composição global do sistema, independentemente de seu tipo, composição e conjunto de componentes. Essas funcionalidades incluem uma grade temporal, definida a partir de uma taxa de amostragem e um número de amostras, seeds de ruído, para evitar viéses e replicar ruídos com uma mesma seed, e o sinal, que será passado através de todo o sistema.
Alguns arquivos:
- units.py: Constantes universais, funções de conversão e fórmulas básicas da física e óptica. As convenções de fórmula que envolvem grandezas relativas (dB) utilizam a notação de potência, e não de amplitude.
- grid.py: grade em tempo/frequência da simulação. Todos os sinais (excetos o da classe Digital) respeitam essa grade, pois os sinais utilizam os atributos 'número de amostras' e 'taxa de amostragem', que definem a grade. TODO: calcular a grade sem precisar desses atributos
- context.py: constituída pela grade + seeds. Seeds são números que utilizamos para gerar determinados resultados. No nosso caso, temos uma seed raiz, que define os sorteios dos componentes (o ruído de fase do laser, a ASE do EDFA, os ruídos do fotodetector e a birrefringência da fibra), e uma seed do canal, que gera uma sequência de bits. Uma mesma seed irá gerar mesmo ruído ou mesma sequência de bits
- signals.py: possui talvez as classes mais importante em todo o programa. O sinal tem três representações, e cada uma guarda uma SignalGeometry, que reúne os tamanhos do canal (símbolos, bits por símbolo, amostras por símbolo e polarizações). É composição, e não herança: nenhuma das três é uma SignalGeometry, todas têm uma. As três são:
  - Waveform: sinal analógico complexo amostrado na grade de 'grid'. Está em quase todo o sistema, do driver ao receptor, inclusive no DSP com símbolos conhecidos. O atributo 'domain' diz se o sinal é elétrico ou óptico, e o 'reference_offset' diz onde está a referência da envoltória em relação à frequência central,
  - DigitalSignal: sinal fora da grade, com taxa de amostragem própria, e sem 'reference_offset' (está em banda base). São os símbolos do transmissor (saída do Mapper, uma amostra por símbolo), a saída do ADC e a do DSP. O sinal digital tem um tratamento distinto, pois, apesar do Waveform ser um sinal 'digital' (pois estamos trabalhando em um simulador, que, naturalmente, trabalha no mundo digital), aqui estamos isolando essas características para evitar que isso afete a simulação,
  - Bits: os bits de cada polarização, sem atributos de amostragem. Saem da fonte de bits, entram no Mapper e no medidor, e saem do demapeador.
O 'samples_per_symbol' da SignalGeometry depende do sinal que a guarda: no Waveform é o da grade (16, por exemplo), e no DigitalSignal é o do DSP (2) ou 1, nos símbolos. As amostras por símbolo de um canal na grade saem de `grid.samples_per_symbol`, a mesma conta na resolução e nos acionamentos.

## No simulador

A simulação precisa de algumas configurações que chamamos de 'globais'. Essas configurações vivem acima de todos os outros níveis do simulador (inclusive do sistema simulado), pois a partir delas podemos definir todo o resto das configurações, funcionamento do sistema, cálculos e etc.
Uma limitação que possuímos aqui é que, como o simulador funciona em um computador, que opera de forma digital, tudo o que é criado aqui também está no domínio digital. Um sinal analógico aqui é, na verdade, um sinal analógico amostrado. Por conta dessa limitação, o sistema opera até uma taxa de amostragem específica, e, acima dela, não se pode garantir a fidelidade da simulação.
O usuário pode afetar o 'core' do sistema da seguinte forma:
- no sistema: a frequência central e o espaçamento entre canais,
- por canal: formato de modulação, taxa de símbolos, polarização e a semente dos bits,
- na simulação: amostras por símbolo, número de símbolos e a seed dos ruídos.
O programa calcula a taxa de amostragem, o número de amostras, os bits por símbolo (pelo formato
de modulação) e a posição de cada canal em relação ao centro da banda, na ordem em que os canais
foram listados. O número de símbolos pode ser arredondado para cima.
