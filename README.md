# Simulação da Dinâmica da Hepatite A com Modelo SIR e Vacinação

Implementação computacional do artigo **"Efeito da Temporização da Vacinação na Dinâmica da Hepatite A: Uma Abordagem com Modelo SIR"**.

Este projeto implementa um modelo epidemiológico SIR com vacinação dependente do tempo para analisar o impacto do momento de início da imunização sobre a propagação da hepatite A em cenários de alta endemicidade.

---

## Estrutura do Projeto

```text
.
├── AI_DISCLAIMER.md          # Declaração de uso de IA no desenvolvimento
├── article/                  # Artigo científico
├── figures/                  # Figuras e gráficos gerados
├── results/                  # Resultados numéricos (.csv)
├── run_sir.py                # Script principal da simulação
├── sir_model.py              # Implementação do modelo SIR
├── requirements.txt          # Dependências do projeto
└── README.md
```

---

# Modelo Matemático

O projeto utiliza um **modelo SIR com vacinação dependente do tempo**, descrito pelo sistema

```text
dS/dt = -β(SI/N) - v(t)S

dI/dt =  β(SI/N) - γI

dR/dt =  γI + v(t)S
```

onde:

- **S** representa os indivíduos suscetíveis;
- **I** representa os indivíduos infectados;
- **R** representa os indivíduos recuperados ou imunizados;
- **β** é a taxa de transmissão;
- **γ** é a taxa de recuperação;
- **v(t)** representa a taxa de vacinação ao longo do tempo.

---

# Cenários Simulados

| Cenário | Descrição |
|----------|-----------|
| Sem vacinação | Evolução natural da epidemia |
| Vacinação no dia 0 | Campanha iniciada antes da transmissão |
| Vacinação no dia 7 | Vacinação infantil precoce |
| Vacinação no dia 60 | Campanha iniciada após o início da epidemia |

Em todos os cenários com vacinação foi utilizada uma taxa constante correspondente à imunização de **1% dos suscetíveis por dia**.

---

# Resultados

## Comparação dos cenários

| Vacinação precoce | Vacinação tardia |
|:-----------------:|:----------------:|
| <img src="figures/scenario_comparison_early.png" width="420"> | <img src="figures/scenario_comparison_late.png" width="420"> |
| Comparação entre ausência de vacinação e vacinação iniciada no dia 0. | Comparação entre vacinação infantil (dia 7) e vacinação tardia (dia 60). |

---

## Curva de infectados

<p align="center">
<img src="figures/infectious_curve.png" width="700">
</p>

Comparação da evolução temporal do número de indivíduos infectados para todos os cenários simulados.

---

# Instalação

Clone o repositório

```bash
git clone https://github.com/seu-usuario/Simulacao-Hepatite-A-Modelo-SIR.git
```

Entre no diretório

```bash
cd Simulacao-Hepatite-A-Modelo-SIR
```

Crie um ambiente virtual

```bash
python -m venv .venv
```

Linux/macOS

```bash
source .venv/bin/activate
```

Windows

```powershell
.venv\Scripts\activate
```

Instale as dependências

```bash
pip install -r requirements.txt
```

---

# Execução

Execute a simulação com

```bash
python run_sir.py
```
---

# Dependências

- Python 3.11+
- NumPy
- SciPy
- Matplotlib
- Pandas

---