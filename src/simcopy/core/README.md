## Core

'Core' é a pasta que tem as funcionalidades centrais do SimCOPy, utilizadas na composição global do sistema, independentemente de seu tipo, composição e conjunto de componentes. Essas funcionalidades incluem uma grade temporal, definida a partir de uma taxa de amostragem e um número de amostras, seeds de ruído, para evitar viéses e replicar ruídos com uma mesma seed, e o sinal, que será passado através de todo o sistema.
Alguns arquivos:
- units.py: Constantes universais, funções de conversão e fórmulas básicas da física e óptica. As convenções de fórmula que envolvem grandezas relativas (dB) utilizam a notação de potência, e não de amplitude.
- context.py: constituída pela grade + seeds. Seeds são números que utilizamos para gerar determinados resultados. No nosso caso, temos uma seed raiz, que define os sorteios dos componentes (o ruído de fase do laser, a ASE do EDFA, os ruídos do fotodetector e a birrefringência da fibra), e uma seed do canal, que gera uma sequência de bits. Uma mesma seed irá gerar mesmo ruído ou mesma sequência de bits
- signal.py: possui talvez as classes mais importante em todo o programa. A grade (`TimeGrid`), a taxa de amostragem e o número de amostras, de onde saem o tempo e a frequência. O sinal (`Signal`) e os bits (`Bits`), e cada um guarda uma SignalGeometry, que reúne os tamanhos do canal (símbolos, bits por símbolo, amostras por símbolo e polarizações). É composição, e não herança: nenhum dos dois é uma SignalGeometry, os dois têm uma. Os dois são:
  - Signal: amostras complexas numa grade, elétricas ou ópticas. Na grade da simulação, do acionamento ao receptor, inclusive no DSP com símbolos conhecidos; numa grade própria, os símbolos do transmissor (saída do mapeador, uma amostra por símbolo) e a saída do ADC e do DSP. Saber se um sinal está na grade da simulação é comparar as grades, `x.grid == ctx.grid`, e não há um campo que possa contradizer a grade. O atributo 'domain' diz se o sinal é elétrico ou óptico, o 'reference_offset' diz onde está a referência da envoltória em relação à frequência central, e o 'resolution_bits' diz se o ADC já quantizou o sinal. A 'symbol_rate' fica guardada porque, na grade da simulação, as amostras por símbolo são arredondadas; depois do mux, no campo de vários canais, ela é None. `Signal.at_rate` monta um sinal elétrico numa grade própria, de amostras por símbolo vezes a taxa de símbolos, com o número de amostras que chegou (no ADC, o que sai de fato da dizimação),
  - Bits: os bits de cada polarização, sem grade. Saem da fonte de bits, entram no mapeador e no medidor, e saem do demapeador.
O 'samples_per_symbol' da SignalGeometry é o da grade do sinal: na grade da simulação, 16, por exemplo; na saída do ADC, o do DSP (2); nos símbolos, 1. As amostras por símbolo de um canal na grade da simulação saem de `signal.samples_per_symbol`, a mesma conta na resolução e nos acionamentos.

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
