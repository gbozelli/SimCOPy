# pipeline

No pipeline ocorre a simulação em si, e a entrega dos resultados. Por exemplo, ao carregar um arquivo '.yaml', o fluxo natural é esse:

carregar -> resolver -> validar -> montar -> rodar -> medir

Num diagrama de fluxos, a informação fica assim:

```mermaid
flowchart TD
    arquivo[/"arquivo YAML ou JSON"/] --> io["carregamento e chegagem"]
  subgraph carregamento["config"]
    io -->|"para no primeiro erro"| fim1(["não carrega"])
    io --> configs["SystemConfig + SimulationConfig"]
  end
    subgraph validacao["validation"]
        validate["validação"] --> resolve["configurações derivadas entre classes"]
        resolve --> regras["regras"]
        regras --> lista["lista de violações"]
    end

    configs --> validate

    lista --> erro{"algum erro?"}
    erro -->|sim| fim2(["simulação não roda"])
  subgraph componentes["components"]
    erro -->|não| montagem["montagem dos blocos"]
  subgraph kernel["kernels"]
    montagem --> roda["roda a simulação"]
  end
    roda --> resultado(["resultado de medição + avisos"])
  end
```

Ao final da simulação, são entregues as métricas (SER, BER, fator Q, SNR), a saída de cada estágio no domínio do tempo. Estágios são um conjunto de componentes, denominados como transmissão, enlace e recepção.


## sweep

O sweep pode ser feito quando queremos analisar uma ou mais variáveis dentro de um intervalo. Por exemplo, quando queremos analisar a variação da BER conforme a potência varia entre um valor mínimo e um valor máximo. Os cálculos também podem ser reaproveitados: se variamos um parâmetro na fibra, não precisamos calcular novamente a saída do transmissor, já que ela sempre será a mesma:

```python
from simcopy.pipelines.runner import run_file, sweep

r = run_file("examples/imdd_ook_mzm.yaml")
r.metrics[0].q                      # fator Q do canal 0
r.output("link.span0.fiber")        # sinal na saida de qualquer estagio
s = sweep(r.system, r.simulation, "link.spans[0].fiber.length", np.arange(20e3, 41e3, 1e3))
```

Os pontos também podem rodar ao mesmo tempo, cada um num processo, com `processes` (`None` usa um processo por núcleo; na linha de comando, `--processes`). Nesse caso cada ponto roda inteiro, sem reaproveitar os estágios, mas as métricas são as mesmas, porque o ruído de cada bloco sai da semente e não da ordem. Cada processo guarda uma simulação inteira na memória: com 2^18 símbolos, de 1 a 2 GB. No Windows, um script que use a varredura em paralelo precisa do `if __name__ == "__main__":`. Sem `simulation.threads`, os núcleos são divididos entre os processos, para não haver mais threads que núcleos.

## Execução dos estágios

O pipeline é uma lista de estágios, cada um com as suas entradas. Com `simulation.threads` diferente de 1, cada estágio roda numa thread assim que as entradas dele ficam prontas: os transmissores dos canais rodam juntos, e depois do enlace, os receptores. `None` (padrão) usa uma thread por núcleo, e 1 roda em sequência. O resultado é o mesmo nos dois casos, porque cada bloco sorteia o ruído pelo seu id, e não pela ordem.

As threads dividem a memória, ao contrário dos processos da varredura, mas só rodam ao mesmo tempo quando o bloco libera o interpretador do Python: as contas do numpy e do scipy, a fibra na GPU e os laços do DSP cego, compilados pelo Numba ('kernels/rx/dsp.py'). No 400ZR com 16384 símbolos, na GPU em precisão simples, a simulação caiu de 5,7 s em sequência para 3,7 s com as threads.

Com `simulation.measured_channels`, só os canais pedidos são recebidos e medidos. Os outros continuam a ser transmitidos, porque passam pela fibra e interferem nos medidos. Os estágios que sobram são os dos canais pedidos e aqueles de que eles dependem ('prune' em 'runner.py'), e as métricas dos canais pedidos são as mesmas da simulação completa. No 400ZR, medir só o canal 2 tira três dos quatro receptores, a parte mais demorada depois da fibra.

## link.py

A parte comum das duas montagens: o mux, que só existe com mais de um canal, e o enlace (booster, fibras e amplificadores), depois dos transmissores. Também guarda os tipos da montagem e a frequência absoluta de cada canal. O IMDD e o coerente só montam o transmissor e o receptor de cada canal.

## imdd,py

A montagem devolve uma lista de (id, bloco, entradas), na ordem de execução. `entradas` sao os ids dos estágios cujas saídas o bloco recebem. Com um só canal: transmissor (bits -> mapeador -> acionamento -> laser ou modulador) -> enlace -> receptor -> medidor ('chN.measure', OOK ou PAM, com a corrente e os bits). O IMDD não tem demapeador: o limiar de decisão sai do próprio medidor. Com N canais: N transmissores -> mux -> enlace (campo agregado) -> N receptores.
As condicionais da cascata são escolhas da montagem. Os ids sao a chave das sementes dos blocos novos e o rotulo de cada estagio no resultado.

## coherent.py

Montagem do sistema coerente. Ordem de execução por canal (entre parênteses, os estágios opcionais):

```
bits -> mapeador -> acionamento de Nyquist -> laser CW -> modulador IQ -> (controle de potência)
N canais -> mux -> enlace (booster, fibras, amplificadores)
(filtro do canal) -> oscilador local -> híbrida de 90° + detecção balanceada
com DSP:   compensação de dispersão -> (desvio de frequência) -> (filtro casado)
sem DSP:   (MI e GMI) -> medidor
DSP cego:  ADC -> receptor cego -> alinhamento aos dados -> demapeador -> (MI e GMI) -> medidor
conhecidos: receptor com os símbolos conhecidos -> demapeador -> (MI e GMI) -> medidor
```

Os ids novos são 'chN.tx.mapper', 'chN.rx.dsp', 'chN.rx.aligner', 'chN.rx.demapper', 'chN.information' e 'chN.measure'. O medidor é sempre o último estágio do canal, e as métricas do resultado são a saída dele. Os símbolos do resultado são a entrada do demapeador. A MI e a GMI ('chN.information') só existem com a chave `mutual_information` da simulação (ligada por padrão): ficam em `Result.information`, e o JSON as junta às métricas do canal.

O laser CW é um estágio próprio. O modulador recebe a portadora e o sinal elétrico, e o oscilador local travado no laser do transmissor recebe a mesma saída do laser. O laser só usa a entrada para saber a grade e o canal. O oscilador local livre é outro laser CW, com o seu próprio ruído de fase.
Com mais de um canal, o mux leva cada canal para a sua posição, e cada receptor começa pelo filtro óptico do seu canal. O oscilador local fica na frequência do canal mais o desvio pedido na configuração.
O receptor com os símbolos conhecidos ('components/rx/data_aided.py') recebe o sinal e a saída do mapeador. No modo cego, o alinhamento ('components/measurement/aligner.py') só casa a saída com os dados. O ADC só existe no modo cego: com símbolos conhecidos, a reamostragem para 2 amostras por símbolo acontece no receptor, sem quantização.
A montagem não recusa nada: o que ela não cobre (dupla polarização sem DSP, pulso de raiz do cosseno levantado sem DSP, canais IMDD e coerentes juntos etc.) já é recusado na construção da configuração ou na validação ('validation/README.md', seção "Onde fica cada checagem").
