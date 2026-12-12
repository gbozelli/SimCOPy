## Core

'Core' é a pasta que tem as funcionalidades centrais do SimCOPy, utilizadas na composição global do sistema, independentemente de seu tipo, composição e conjunto de componentes. Essas funcionalidades incluem uma grade temporal, definida a partir de uma taxa de amostragem e um número de amostras, seeds de ruído, para evitar viéses e replicar ruídos com uma mesma seed, e o sinal, que será passado através de todo o sistema.
Alguns arquivos:
- units.py: Constantes universais, funções de conversão e fórmulas básicas da física e óptica. As convenções de fórmula que envolvem grandezas relativas (dB) utilizam a notação de potência, e não de amplitude.
- grid.py: grade em tempo/frequência da simulação. Todos os sinais (excetos o da classe Digital) respeitam essa grade, pois os sinais utilizam os atributos 'número de amostras' e 'taxa de amostragem', que definem a grade. TODO: calcular a grade sem precisar desses atributos
- context.py: constituída pela grade + seeds. Seeds são números que utilizamos para gerar determinados resultados. No nosso caso, temos uma seed raiz, que define os ruídos (gerados pelos componentes, como fibra, EDFA, fotodetector) e uma seed do canal, que gera uma sequência de bits. Uma mesma seed irá gerar mesmo ruído ou mesma sequência de bits
- signals.py: possui talvez as classes mais importante em todo o programa. Constituído pela classe SignalGeometry, que reúne alguns atributos comuns a sinais do sistema. Não necessariamente todo sinal terá todos esses atributos, mas é importante que todo sinal no sistema compartilhe a mesma classe para que ela seja intercambiável entre os componentes. Essa classe oferece atributos para mais quatro classes:
  - Waveform: sinal montado com a grade de 'grid', é simplesmente um sinal analógico complexo amostrado. Está em toda a parte do sistema, exceto no DSP e no ADC, onde aparece o DigitalSignal. O atributo 'Domain' ajuda a identificar se o domínio é elétrico ou óptico.
  - DigitalSignal: sinal montado com uma grade própria, tem taxa de amostragem própria, e não tem a propriedade f0 (sinal em banda base). O sinal digital tem um tratamento distinto, pois, apesar do Waveform ser um sinal 'digital' (pois estamos trabalhando em um simulador, que, naturalmente, trabalha no mundo digital), aqui estamos isolando essas características para evitar que isso afete a simulação. Os processos de cada sinal são isolados para tornar a simulação mais realista.
  - Bits: será deprecado em breve, mas atualmente é usado no cálculo da BER. É um sinal semelhante ao DigitalSignal, porém sem atributos de amostragem.
  - Symbols: sem uso hoje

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
