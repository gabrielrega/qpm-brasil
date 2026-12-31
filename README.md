# QPM Brasil

Modelo de hiatos trimestral para o Brasil em um único script R: baixa os dados públicos, resolve e filtra o modelo e grava o cenário base em CSV.

```
Rscript qpm.R
```

Requer R 4.1 ou mais novo e o pacote `jsonlite`. Leva cerca de 40 segundos, quase tudo em download.

## De onde vem

É o núcleo do [fpas-qpm](https://github.com/gabrielrega/fpas-qpm) (v1.37.1) reescrito em R: mesmas equações, calibração, filtro de Kalman com borda irregular e projeção. Ficam só lá os tunes, os satélites, os blocos a jusante, o congelamento e o painel. A nota técnica do modelo está na [documentação do FPAS](https://gabrielrega.github.io/fpas-qpm/docs/).

Conferência de 30/12/2026, com os mesmos dados e a mesma regra para o Brent e o CPI dos EUA: trajetórias, faixas e decomposição iguais às do FPAS até a segunda casa decimal (maior diferença nas trajetórias: 0,002).

**Duas diferenças propositais.** A primeira é a trajetória do Brent (ver Premissas). A segunda: não há CPI dos EUA de outubro de 2025, e o 4º trimestre fica incompleto. O FPAS v1.37.1 calcula o CPI do 1º trimestre de 2026 contra o 3º de 2025 e anualiza dois trimestres como se fossem um (6,2% em vez de cerca de 3%). Aqui o dado fica em branco e o filtro o estima. Efeito dela em 30/12/2026: juro neutro do 3º tri de 6,34% para 6,39%; Selic projetada até 0,04 p.p. maior.

Mudou a calibração ou uma equação no FPAS? É preciso repetir aqui, na seção 1 do script.

## Resultados (`resultados/`)

| Arquivo | Conteúdo |
|---|---|
| `projecao_anual.csv` | PIB, IPCA, Selic e câmbio por ano, nas definições do Focus. Meta Selic, PTAX de dezembro e PIB já conhecidos entram no lugar da estimativa |
| `projecao_trimestral.csv` | 31 variáveis por trimestre, histórico desde 2004 e projeção até 2032T4 |
| `faixas.csv` | Projeção central e faixas de 70% e 90% (incerteza do filtro e dos choques; não inclui a dos parâmetros) |
| `decomposicao.csv` | Contribuição de cada grupo de choques, desde 2015, em taxas contínuas (próximas de p.p.) |
| `base_modelo.csv` | Base trimestral que entra no filtro, em 100·log e taxas contínuas |
| `fontes.csv` | Fonte, último dado e se a série foi baixada ou veio da cópia local |
| `painel.png` | IPCA, Selic, PIB, hiato, câmbio e juro real |

Taxas em % a.a. comum, hiatos em %, câmbio em R$/US$ (o real, a preços de `PRECOS_DE`), Brent em US$/barril, fiscal em % do PIB. Cada rodada sobrescreve a anterior.

`dados/` guarda as séries brutas. Se uma fonte falhar ou vier incompleta, o script usa a última cópia, avisa no console e registra em `fontes.csv`.

## Como ler

É o cenário do modelo, sem julgamento. O FPAS projeta 16 trimestres; aqui a projeção vai até 2032T4. Nos anos finais, ela reflete sobretudo a calibração, não os dados recentes:

- o crescimento volta ao potencial (2% em taxa contínua); 2028 e 2032 são bissextos, e o dia a mais eleva o PIB do ano;
- o IPCA para acima de 3%, porque a meta percebida quase não volta à do CMN (`rho_tar` = 0,995);
- o juro neutro sobe com o prêmio de risco enquanto a dívida cresce;
- depois do último valor da premissa, o preço real do Brent fica constante e o nominal acompanha a inflação dos EUA.

Os meses de IPCA já divulgados de um trimestre ainda aberto não entram na conta (no FPAS, isso é papel dos satélites), então o IPCA do ano corrente pode ficar longe do que os dados mensais já indicam.

## Premissas

São dois arquivos, com uma linha por período e uma coluna por variável.

**`premissas/eua.csv`, obrigatório.** O modelo não projeta os EUA: lê daqui.

| Coluna | Unidade |
|---|---|
| `hiato_eua` | % do PIB potencial |
| `cpi_eua` | % a.a., trimestral anualizado, dessazonalizado |
| `fed_funds` | % a.a., média do trimestre |
| `juro_neutro_eua` | % a.a., real |

Os valores são a trajetória que o próprio QPM projetava em 30/12/2026, até haver um modelo próprio dos EUA. Esse modelo pode regravar o arquivo inteiro, do trimestre em curso até `FIM`. Conforme os dados saem, eles substituem o arquivo; no trimestre em curso, o que ainda não saiu vem dele (e aparece em `base_modelo.csv`). As equações dos EUA continuam no script para filtrar o histórico e formar as expectativas dos agentes.

**`premissas/premissas.csv`, opcional.** Célula vazia não impõe nada; sem o arquivo, vale o comportamento da terceira coluna.

| Coluna | Unidade | Sem valor | Depois do último valor |
|---|---|---|---|
| `brent` | US$/barril, nominal | começa na última cotação | preço real constante |
| `crescimento_potencial` | % a.a. | modelo: volta devagar a 2% | constante |
| `cambio_real_equilibrio` | R$/US$ a preços de `PRECOS_DE` (2026T3) | modelo: praticamente constante | constante |

Exemplo (valores ilustrativos):

```
periodo,brent,crescimento_potencial,cambio_real_equilibrio
2027Q1,85,,
2027,,1.8,
2028,80,,5.4
```

Nos dois arquivos:

- `2027Q1` é a média do trimestre; `2028`, a média do ano. Dá para misturar e pular períodos: o que falta até o último valor é preenchido com a trajetória mais suave que respeita os dados. Também aceita `;` com vírgula decimal.
- As de `premissas.csv` valem a partir do primeiro trimestre ainda sem dados. Valores para períodos anteriores são ignorados, com aviso.
- Depois do último valor, as dos EUA também ficam constantes.
- Cada trajetória é surpresa a cada trimestre: os agentes não a antecipam (a regra padrão dos tunes no FPAS). Por isso, uma apreciação de equilíbrio imposta não reduz o juro neutro.
- As faixas em torno da projeção continuam com a largura do modelo.
- Mudar `PRECOS_DE` muda a unidade de `cambio_real_equilibrio`: refaça os valores do arquivo.

As premissas usadas aparecem no console e no fim de `fontes.csv`.

## Configurar

No topo do script: `INICIO`, `FIM` (último trimestre projetado), `PRECOS_DE`, `FAIXAS` e `DECOMPOR_DESDE`. Parâmetros, desvios dos choques e equações ficam na seção 1; as equações são texto, com `X{-1}` para defasagem e `X{+1}` para expectativa.
