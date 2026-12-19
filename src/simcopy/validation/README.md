# Validation

## Validação e checagem da configuração

A etapa de validação olha uma variável, ou uma classe, de cada vez (inclui checagem de tipo, faixa de valores, campos obrigatórios, configurações discrepantes), e se as configurações fazem sentido e não geram divergências.
A etapa de validação vê se esse sistema pode ser simulado com essas configurações, e se o resultado vai ser confiável. Para isso ela olha combinações entre classes diferentes, quase sempre usando as variáveis derivadas de 'resolve.py'. Por exemplo, para saber se a banda dos canais cabe na taxa de amostragem, é preciso conhecer a taxa de símbolos e o fator rolloff de cada canal, o espaçamento (sistema) e a taxa de amostragem (simulação).
Essas regras não podem ficar nas classes do sistema ('config/system.py' e os arquivos que ele usa) ou da simulação ('config/simulation.py'), pois o sistema precisaria conhecer a simulação, e vice-versa.
Diferente da checagem da configuração, a validação não para na primeira violação. Todas as regras rodam, e todas as violações são devolvidas de uma vez, cada uma com:
- a regra que a encontrou,
- erro ou aviso,
- a mensagem, que diz o canal ou o span e os valores envolvidos,
- uma sugestão de como resolver.
Um erro impede a simulação, pois o resultado não teria sentido (por exemplo, uma banda que não cabe na grade). Um aviso deixa a simulação rodar, mas indica que o resultado pode não representar bem o sistema (por exemplo, poucos símbolos na janela para medir a BER). 
Os avisos são entregues junto do resultado da simulação.

```mermaid
flowchart TD
    arquivo[/"arquivo YAML ou JSON"/] --> io["carrega e checa cada variável"]
    io -->|"para no primeiro erro"| fim1(["não carrega"])
    io --> configs["SystemConfig + SimulationConfig"]

    subgraph validacao["validation/rules.py"]
        validate["validação"] --> resolve["configurações derivadas entre classes"]
        resolve --> regras["regras"]
        regras --> lista["lista de violações"]
    end

    configs --> validate

    lista --> erro{"algum erro?"}
    erro -->|sim| fim2(["simulação não roda"])
    erro -->|não| montagem["pipelines/<br/>monta os blocos"]
    montagem --> roda["roda a simulação"]
    roda --> resultado(["resultado + avisos"])
```

## base.py

Define as classes usadas pelas regras:
- Severity: gravidade da violação, ERROR ou WARNING,
- Violation: uma violação, com a regra que a encontrou, a gravidade, a mensagem e a sugestão,
- ValidationFailed: Carrega a lista completa de violações.

## rules.py

Cada regra é uma função que recebe o sistema, a simulação e as derivadas de 'resolve.py', e devolve uma lista de violações (vazia se está tudo certo). A tupla ALL reúne todas as regras, e a função validate roda todas elas, nessa ordem.
A validação é chamada em dois lugares:
- antes de rodar a simulação ('pipelines/runner.py'): se houver algum erro, a simulação não começa, e nenhum array é alocado,
- no comando 'simcopy validate' ('cli.py'), que só mostra as violações, sem simular.

Regras de amostragem e grade:
- RequiresNyquistSatisfied (erro): a banda ocupada pelos canais, com a margem de alargamento da simulação, precisa caber em metade da taxa de amostragem,
- IntegerSamplesPerSymbol (erro): a taxa de amostragem precisa ser múltipla inteira da taxa de símbolos de todos os canais,
- FFTSizeIsEfficient (aviso): o número de amostras não é potência de 2, e a FFT fica mais lenta,

Regras de janela e medida:
- WindowFitsSymbols (aviso): menos de 1024 símbolos na janela, poucos para medir a BER,
- WindowHoldsWholeSymbols (erro): no coerente, a janela precisa ter um número inteiro de símbolos de cada canal, porque o pulso de Nyquist é periódico na janela,
- EdgeGuardFitsWindow (erro ou aviso): no IMDD, os símbolos descartados nas bordas da janela não podem deixar menos de 2 símbolos para medir (erro), e menos de 100 já dá um erro estatístico grande (aviso),
- ChannelSeedsAreDistinct (aviso): canais com a mesma seed transmitem os mesmos bits.

Regras de canais e enlace:
- SingleChannelKind (erro): canais IMDD e coerentes no mesmo sistema, que a montagem não cobre,
- MeasuredChannelsExist (erro): simulation.measured_channels pede um canal que não está no sistema,
- IMDDWDMNeedsDemuxFilter (erro): no IMDD com mais de um canal, cada receptor precisa do filtro do demux (rx.optical_filter),
- ChannelsDoNotOverlap (aviso): o espaçamento entre canais vizinhos é menor que a banda ocupada por eles,
- SSFMStepResolvesNonlinearity (aviso): o passo máximo da SSFM é maior que um décimo do comprimento não linear da fibra,
- IMDDPowerBelowBrillouin (aviso): no IMDD, a potência por canal que entra numa fibra longa passa do limiar do Brillouin, efeito que o simulador não tem. O espalhamento Brillouin estimulado devolve a potência que passa do limiar para trás, e o modelo dele exigiria propagar a onda contrária na fibra. Por isso o simulador não tem o modelo, e o aviso aponta os casos em que o resultado deixa de valer.

Regras do canal coerente:
- CoherentNeedsCarrierRecovery (aviso): sem DSP no receptor, a portadora não é recuperada, e um oscilador local livre ou com desvio de frequência faz a constelação girar,
- LOOffsetWithinEstimator (aviso): o desvio do oscilador local passa do que o estimador de frequência alcança, Rs/16 com rx.dsp.frequency_offset e Rs/8 no receptor cego.

## Onde fica cada checagem

- o que olha uma classe só fica no `__post_init__` dela, e a configuração nem chega a ser criada. Por exemplo: dupla polarização sem rx.dsp, 16QAM ou 64QAM com pulso de raiz do cosseno levantado sem rx.dsp (falta o filtro casado), DSP cego sem 2 amostras por símbolo no ADC, amplificador sem o ganho ou a potência do seu modo,
- o que cruza classes é regra aqui,
- o que depende do sinal fica no bloco, como SignalError. Ele funciona como um `assert`: se aparecer com uma configuração validada, falta uma regra.

Com isso, a montagem em 'pipelines/' não recusa nada. O teste 'pipelines/tests/test_assembly.py' confere que o que ela recusava antes já é recusado na construção da configuração ou aqui, e que tudo o que passa pela validação é montado.
