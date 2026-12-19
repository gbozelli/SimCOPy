# simcopy

O pacote é dividido em camadas, e cada uma só importa as de baixo: core, analysis, config, validation, kernels, components, pipelines e plotting. Cada pasta tem o seu README. Este cobre os três arquivos que ficam na raiz do pacote.

## analysis.py

Vistas de um sinal para gráficos e telas: potência instantânea, chirp, espectro óptico, espectro elétrico e diagrama de olho. As funções devolvem números, nunca figuras, então o mesmo cálculo serve às figuras, aos notebooks e à interface [4]. Só depende de core.
A convenção de frequência fica escrita aqui uma vez. A portadora é exp(−iω0t), como no Agrawal, então o chirp é −(1/2π)·dφ/dt, positivo para o azul [1, Eq. 3.4.1], e o eixo óptico é o oposto do eixo da FFT ('kernels/README.md', seção Convenções). O chirp só é calculado onde a potência passa de 2 % do máximo, porque onde não há luz a fase não é definida.
O espectro óptico soma as polarizações e usa uma janela de Hann, porque a fase do laser não fecha na janela e o espectro vazaria. A média móvel faz o papel da banda de resolução de um analisador de espectro. O espectro elétrico é unilateral, da parte real, sem o nível médio. O olho tem um traço de dois símbolos para cada símbolo medido, centrado no instante de decisão.

## cli.py

Linha de comando, instalada também como o comando 'simcopy':

```
python -m simcopy.cli validate examples/400zr_4ch_75ghz.yaml
python -m simcopy.cli resolve examples/400zr_4ch_75ghz.yaml
python -m simcopy.cli run examples/imdd_ook_mzm.yaml -o resultados/mzm
python -m simcopy.cli sweep examples/imdd_ook_dml.yaml --param link.spans[0].fiber.length --range 20e3 40e3 1e3 -o resultados/dml
```

Todos os comandos aceitam YAML ou JSON e começam descrevendo o cenário: canais, grade e fibras. Depois:
- resolve para aí,
- validate lista as violações e sai com erro se alguma for grave,
- run roda o sistema, mostra o tempo de cada estágio e as métricas de cada canal. Com uma pasta de saída, grava as métricas em JSON e, se o matplotlib estiver instalado, a cadeia de cada canal, o olho (IMDD) ou a constelação (coerente), e um gráfico de entrada e saída para cada estágio na grade da simulação,
- sweep varre um campo do início ao fim (incluindo o fim), mostra o fator Q e a BER do primeiro canal a cada ponto e grava o JSON e o gráfico da varredura.

## plotting.py

Figuras dos resultados. Uma função serve a qualquer componente, porque os painéis são escolhidos pelo domínio do sinal, não pelo componente:
- sinal elétrico: forma de onda no tempo e espectro,
- sinal óptico: potência e chirp no tempo e espectro óptico,
- bits: degraus no tempo.

Os blocos nunca desenham. As figuras leem as saídas que o executor guarda de cada estágio e usam as contas de 'analysis.py'. Nenhum bloco, kernel ou montagem importa o matplotlib, e o contrato de camadas do 'pyproject.toml' confere isso.
As figuras prontas são:
- entrada e saída de um estágio,
- a cadeia de um canal no tempo, um painel por estágio,
- o olho do IMDD, com os níveis, o limiar ótimo e o fator Q (no PAM, um Q por olho),
- a constelação do coerente como mapa de densidade, com os pontos ideais e os limiares. Com DSP, uma por polarização, com a mesma escala de cores nas duas,
- a varredura: fator Q e BER. A linha é a BER estimada pelo fator Q, e os círculos vazios são a BER contada, só nos pontos com erros.

O estilo segue o guia de figuras do TCC [2]: fonte Times, matemática em STIX, ticks para dentro nos quatro lados, grade tracejada, sem título dentro do gráfico (o título vira o rótulo do painel, "(a) ...", com fundo branco), legenda sem moldura acima dos eixos, cores primárias com nome, vírgula decimal e constelações como mapa de densidade sem grade. O tamanho é o dos notebooks, com a fonte 2 pt acima da do relatório, porque as figuras dos notebooks são mais largas que os 6,3 pol do relatório.
Cada função aplica o estilo só nas figuras que cria. Para as figuras feitas direto nas células dos notebooks, há uma função que aplica o estilo globalmente. Ela não liga o layout automático, porque as células chamam o ajuste de layout por conta própria, e os dois não convivem numa figura com barra de cores. A família da fonte vai pelo nome, e não por "serif", porque o nome genérico só é resolvido na hora de desenhar, que num notebook acontece depois que a função já saiu do contexto do estilo. As figuras são gravadas em PDF com a fonte embutida, e opcionalmente em PNG. Tamanhos por documento (relatório, slides, artigo) e figuras em inglês estão propostos em [3].

## Testes

Cada pasta tem os testes do seu código, em 'tests/'. Os que entram pelo mesmo lugar que o usuário ficam em dois lugares:
- 'pipelines/tests/': os exemplos de 'examples/' com uma janela curta ('test_examples.py': roda sem erro de validação, os ids dos estágios são os esperados, as métricas são finitas, a mesma semente dá as mesmas métricas e outra semente geral muda o ruído e não os bits), os invariantes ('test_invariants.py') e a física do sistema inteiro ('test_physics.py': orçamento de potência, BER zero sem ruído, fator Q limitado pelo ruído térmico, BER do QPSK e do 16QAM com ruído branco, dispersão compensada e canais do meio piores com espaçamento estreito),
- 'tests/', na raiz do pacote: a linha de comando, as figuras gravadas por ela e 'analysis.py'.

Os testes que levam mais de alguns segundos têm a marca `slow` e ficam fora da execução padrão (`pytest`). Para rodar todos, `pytest -m ""`; só os lentos, `pytest -m slow`. Os casos com `xfail` estrito são defeitos conhecidos: o teste passa a falhar quando o defeito for corrigido, e aí a marca sai.

## Referências

[1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica (tradução de Fiber-Optic Communication Systems), Eq. 3.4.1 (frequência instantânea). Numeração do exemplar usado no projeto; conferir a edição.

[2] Guia de figuras do TCC ('TCC/codigos/guia_figuras.md', seções 1 e 2), fora do repositório.

[3] 'memory/docs/proposta_figuras.md' (notas locais, fora do git).

[4] 'memory/docs/mapa_arquitetura.md', seção 5.12: dados para plotagem (notas locais, fora do git).
