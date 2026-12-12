# Infraestrutura do repositório: documentação, lançamentos, CI e organização. Proposta para discussão (2026-11-24)

O objetivo é deixar o repositório pronto para a revisão do código, a documentação final e a
interface de março de 2027 (app de desktop). Nada daqui foi implementado. Cada item é independente
e pode ser aprovado ou recusado sozinho. Os arquivos de configuração são exemplos para conferir, não
versões finais.

## 0. Estado atual (conferido em 2026-11-24)

| Item | Situação |
|---|---|
| Licença | o `pyproject.toml` diz MIT, mas não há arquivo `LICENSE` |
| Build | `hatchling`, versão fixa `0.1.0.dev0` no `pyproject.toml` |
| `tests.yml` | pytest em Python 3.11, 3.12 e 3.13, cobertura enviada ao Codecov; passa |
| `lint.yml` | `ruff check src/` em Python 3.10 (o pacote exige 3.11 ou mais); falha desde outubro, 100 avisos, 79 corrigíveis com `--fix` |
| `security.yml` | CodeQL toda segunda; passa |
| `publish.yml` | publica no PyPI a cada release, em Python 3.10 |
| `import-linter` | contrato de camadas configurado no `pyproject.toml`, mas não roda no CI |
| Notebooks | saídas guardadas no git (o 09 tem 6 MB, o 07 tem 5 MB); `.py` emparelhados só do 01 ao 06 |
| Dependências | `requirements.txt` repete o `pyproject.toml` |
| Raiz | `draft.py`, `draft_fixed.py` e `plot_results.py` soltos |
| `.github/workflows/` | tem um `PyCOSim.code-workspace`, que é arquivo de editor |
| Documentação | 35 arquivos em `docs/`, com três textos de arquitetura que se sobrepõem e planos já substituídos |

## 1. Site de documentação (GitHub Pages)

Proposta: MkDocs com o tema Material, publicado a cada push no `main`. Os `.md` continuam em
`docs/` e viram páginas. A referência da API sai das docstrings (`mkdocstrings`), as equações
aparecem em LaTeX (MathJax) e os notebooks viram páginas (`mkdocs-jupyter`). Para ativar: Settings >
Pages > Source: GitHub Actions. O site fica em `https://gbozelli.github.io/SimCOPy/`.

Alternativa: Sphinx, mais poderoso e mais trabalhoso. Para um projeto com documentação em Markdown,
o MkDocs basta.

`mkdocs.yml` (exemplo):

```yaml
site_name: simcopy
site_description: Simulador modular de sistemas de comunicações ópticas
repo_url: https://github.com/gbozelli/SimCOPy
docs_dir: docs
theme:
  name: material
  language: pt-BR
  features: [navigation.sections, navigation.top, search.suggest, content.code.copy]
markdown_extensions:
  - admonition
  - tables
  - pymdownx.arithmatex: {generic: true}
  - pymdownx.superfences
extra_javascript:
  - https://cdn.jsdelivr.net/npm/mathjax@3.2.2/es5/tex-mml-chtml.js
plugins:
  - search
  - mkdocstrings:
      handlers:
        python:
          paths: [src]
  - mkdocs-jupyter:
      execute: false          # true executa os notebooks na publicação (mais lento)
nav:
  - Início: index.md
  - Arquitetura: arquitetura.md
  - Decisões: decisoes.md
  - Fontes: referencias.md
  - Dispositivos:
      - Laser: laser.md
      - Moduladores: moduladores.md
      - Amplificadores: amplificadores.md
      - Fotodetectores: fotodetectores.md
      - Mux e demux: mux_demux.md
  - Sistemas:
      - IMDD: sistema_imdd.md
      - Coerente: sistema_coerente.md
  - Próximos passos: proximos_passos.md
```

`.github/workflows/docs.yml` (exemplo):

```yaml
name: Documentação
on:
  push:
    branches: [main]
  workflow_dispatch:
permissions:
  contents: read
  pages: write
  id-token: write
jobs:
  build:
    runs-on: ubuntu-latest
    steps:
      - uses: actions/checkout@v4
      - uses: actions/setup-python@v5
        with: {python-version: '3.12'}
      - run: pip install -e . mkdocs-material "mkdocstrings[python]" mkdocs-jupyter
      - run: mkdocs build --strict
      - uses: actions/upload-pages-artifact@v3
        with: {path: site}
  deploy:
    needs: build
    runs-on: ubuntu-latest
    environment: {name: github-pages}
    steps:
      - uses: actions/deploy-pages@v4
```

Com `--strict` o build falha se houver link quebrado, o que obriga a manter os documentos em dia.

## 2. Notebooks sem saídas no git

Proposta: `nbstripout` como hook do git. As saídas não entram nos commits, os diffs ficam legíveis e
o histórico para de crescer a cada execução. As figuras aparecem no site (com `execute: true` no
`mkdocs-jupyter`, ou executando antes do build). Com isso, os `.py` emparelhados (jupytext) deixam
de ser necessários: escolher manter em todos ou em nenhum.

Atenção: o histórico antigo continua com as saídas. Reduzir o tamanho do repositório exige
reescrever o histórico, o que não é necessário.

## 3. Lançamentos (releases)

- Versão pela tag do git com `hatch-vcs` (o build já é `hatchling`): a tag `v0.2.0` define a versão,
  sem editar o `pyproject.toml`.
- Notas do lançamento geradas pelos commits (`feat:`, `fix:`, `docs:`), com o "Generate release
  notes" do GitHub ou com o `release-please`, que também mantém um `CHANGELOG.md`.
- O executável da interface anexado a cada release, construído num runner Windows.
- `publish.yml` (PyPI) desligado até a decisão de publicar, ou disparado só à mão.

`pyproject.toml` (trecho):

```toml
[build-system]
requires = ["hatchling", "hatch-vcs"]
build-backend = "hatchling.build"

[project]
dynamic = ["version"]

[tool.hatch.version]
source = "vcs"
```

`.github/workflows/release.yml` (exemplo, para quando a interface existir):

```yaml
name: Lançamento
on:
  push:
    tags: ['v*']
permissions:
  contents: write
jobs:
  app-windows:
    runs-on: windows-latest
    steps:
      - uses: actions/checkout@v4
        with: {fetch-depth: 0}          # o hatch-vcs precisa das tags
      - uses: actions/setup-python@v5
        with: {python-version: '3.12'}
      - run: pip install . pyinstaller pyside6 matplotlib
      - run: pyinstaller --name simcopy --windowed --onedir app/main.py
      - run: Compress-Archive -Path dist/simcopy -DestinationPath simcopy-windows.zip
      - uses: softprops/action-gh-release@v2
        with:
          files: simcopy-windows.zip
          generate_release_notes: true
```

O caminho `app/main.py` é provisório: depende de onde a interface vai morar.

## 4. Integração contínua (CI)

| Item | Proposta |
|---|---|
| Ruff | rodar `ruff check --fix` uma vez (79 avisos), corrigir os 21 restantes à mão, trocar o Python do `lint.yml` para 3.12 e voltar a exigir que passe |
| `import-linter` | um passo `lint-imports` no `lint.yml`: o contrato de camadas já está no `pyproject.toml` |
| Tipos | `pyright` ou `mypy` com regras leves, primeiro só em `core` e `config` |
| Cobertura | já vai para o Codecov; acrescentar um selo no README e olhar o que as issues #25 a #31 ainda não cobrem |
| Mutações | `scripts/mutacoes.py` num workflow agendado (uma vez por semana), em série |
| Hooks locais | `pre-commit` com Ruff, nbstripout e normalização do fim de linha (os avisos de LF e CRLF) |
| Dependências | uma fonte só: o `pyproject.toml`. O `requirements.txt` sai, ou é gerado. Opcional: `uv` com um arquivo de versões travadas |
| Atualizações | Dependabot para as GitHub Actions e para o pip |

`.pre-commit-config.yaml` (exemplo):

```yaml
repos:
  - repo: https://github.com/astral-sh/ruff-pre-commit
    rev: v0.6.9
    hooks:
      - id: ruff
        args: [--fix]
  - repo: https://github.com/kynan/nbstripout
    rev: 0.7.1
    hooks:
      - id: nbstripout
  - repo: https://github.com/pre-commit/pre-commit-hooks
    rev: v4.6.0
    hooks:
      - id: mixed-line-ending
        args: [--fix=lf]
      - id: end-of-file-fixer
```

As versões (`rev`) são de exemplo: conferir as atuais antes de usar.

## 5. Organização do repositório

| Item | Proposta |
|---|---|
| Licença | criar `LICENSE` (MIT) e `CITATION.cff` (decisão D-12) |
| Código antigo | `draft.py`, `draft_fixed.py` e `docs/02-class/draft.py` para uma pasta `legado/`, com um README dizendo o que é cada um. `plot_results.py` sai (nada o usa) |
| Replicação do VPI | `scripts/experimentos/`, `scripts/compara_vpi.py`, `scripts/catalogo_vpi.py`, `scripts/medidas_constelacao.py`, `scripts/ber_vpi_simcopy.py` e `reference/vpi/` para uma pasta `arquivo/vpi/` (decisão D-26). O notebook 09 pode ficar, como registro, ou ir junto |
| Workflows | tirar o `PyCOSim.code-workspace` de `.github/workflows/` |
| Exemplos | manter o `imdd_ook_dml.json` só se ele testar a leitura de JSON |
| Documentação | juntar `arquitetura.md`, `mapa_arquitetura.md` e os textos de arquitetura das aulas num documento só; mover os planos substituídos (`roadmap.md`, `planejamento.md`, `plano_replicar_vpi.md`, `plano_validacao_cruzada.md`, `revisao_2026-11-14.md`) para `docs/historico/`; criar um `docs/index.md` como página inicial do site |
| Modelos do GitHub | modelo de issue de teste (o texto de `memory/issues/v2/_comum.md`), modelo de PR, `CONTRIBUTING.md` com as regras do projeto (valor esperado literal, mutação, nunca editar um teste para ele passar, fontes por prioridade) |

## 6. Ordem proposta

1. Rápido, antes da revisão: `LICENSE`, limpeza da raiz e dos workflows, Ruff corrigido, nbstripout
   e `pre-commit`.
2. Junto da revisão: o site com MkDocs, com `docs/index.md` e o menu crescendo a cada módulo revisado.
3. Antes de março: versão pela tag e o workflow de lançamento com o executável da interface.
4. Depois: tipos, mutações agendadas, Dependabot.

## 7. Decisões pedidas

- MkDocs ou Sphinx?
- Tirar as saídas dos notebooks do git (nbstripout)? E os `.py` emparelhados: todos ou nenhum?
- Mover o código antigo e a replicação do VPI para `legado/` e `arquivo/vpi/`?
- Desligar o `publish.yml` até decidir publicar no PyPI?
