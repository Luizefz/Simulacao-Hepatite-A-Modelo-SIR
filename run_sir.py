"""
run_sir.py - Execução do modelo SIR para Hepatite A

Simula quatro cenários:
1. Ausência de vacinação (baseline)
2. Vacinação no início da vida (dia 0) – imunização neonatal
3. Vacinação infantil (dia 5) – campanha para crianças pequenas
4. Vacinação tardia (dia 60) – campanha após início da epidemia

Os parâmetros são calibrados com dados de Juruti (PA).
Design clean estilo Apple: fundo branco, tipografia leve, cores suaves.
"""

import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from sir_model import SIRModel, SIRParams, Vaccination

# =============================================================================
# Configurações gerais
# =============================================================================
POPULATION = 1_000_000
T_SPAN = 365
S0 = POPULATION - 5
I0 = 5

# Paleta de cores suaves e profissionais (Apple style)
COLORS = {
    "S": "#4A90D9",   # Azul
    "I": "#E74C3C",   # Vermelho
    "R": "#27AE60",   # Verde
    "V": "#8E44AD",   # Roxo
}

# Cores para os cenários (comparação de infectados)
SCENARIO_COLORS = {
    "Baseline": "#4A90D9",
    "Vacinação dia 0": "#F39C12",
    "Vacinação dia 5": "#2ECC71",
    "Vacinação dia 60": "#E74C3C",
}

# =============================================================================
# Configuração de estilo Apple
# =============================================================================
def setup_style_apple():
    """Configura estilo clean, tipografia sans-serif, fundo branco."""
    plt.style.use('default')
    plt.rcParams.update({
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "axes.edgecolor": "#D0D0D0",
        "axes.linewidth": 0.8,
        "axes.labelcolor": "#333333",
        "axes.labelsize": 11,
        "axes.titlesize": 12,
        "xtick.color": "#555555",
        "xtick.labelsize": 9,
        "ytick.color": "#555555",
        "ytick.labelsize": 9,
        "grid.color": "#E0E0E0",
        "grid.linestyle": "--",
        "grid.linewidth": 0.6,
        "grid.alpha": 0.5,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 10,
        "legend.fontsize": 9,
        "legend.frameon": True,
        "legend.facecolor": "white",
        "legend.edgecolor": "#E0E0E0",
        "legend.fancybox": True,
        "legend.shadow": False,
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    })

# =============================================================================
# Funções auxiliares
# =============================================================================
def compute_metrics(series: dict, population: int) -> dict:
    peak_idx = int(np.argmax(series["I"]))
    final_R = series["R"][-1]
    final_V = series["V"][-1]
    attack_rate = final_R / population
    return {
        "peak_infectious": series["I"][peak_idx],
        "peak_day": series["t"][peak_idx],
        "attack_rate": attack_rate,
        "vaccinated_fraction": final_V / population,
    }

def save_csv(series: dict, filename: str):
    df = pd.DataFrame(series)
    df.to_csv(filename, index=False)

# =============================================================================
# Cenários
# =============================================================================
def run_baseline():
    params = SIRParams()
    model = SIRModel(population=POPULATION, params=params)
    return model.run(T_SPAN, s0=S0, i0=I0)

def run_vaccination(start_day, daily_rate=0.01):
    params = SIRParams()
    vacc = Vaccination(start_day=start_day, daily_rate=daily_rate)
    model = SIRModel(population=POPULATION, params=params, vaccination=vacc)
    return model.run(T_SPAN, s0=S0, i0=I0)

# =============================================================================
# Plotagem com design Apple
# =============================================================================
def plot_scenario_comparison(scenarios_dict, save_path):
    """
    Gera figura com subplots para cada cenário, mostrando S, I, R, V.
    scenarios_dict: dicionário {nome: série}
    """
    setup_style_apple()
    n = len(scenarios_dict)
    fig, axes = plt.subplots(1, n, figsize=(5*n, 4.2), sharey=True)
    if n == 1:
        axes = [axes]

    comp_labels = {
        "S": "Suscetíveis",
        "I": "Infectados",
        "R": "Recuperados",
        "V": "Vacinados",
    }

    for ax, (title, series) in zip(axes, scenarios_dict.items()):
        for comp, color in COLORS.items():
            if comp in series:
                ax.plot(series["t"], series[comp] / POPULATION * 100,
                        label=comp_labels.get(comp, comp),
                        color=color, linewidth=2.0, alpha=0.85)
        ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5)
        ax.set_title(title, fontsize=11, fontweight='normal', pad=10)
        ax.set_xlabel("Dias", fontsize=10)
        ax.set_ylim(0, 105)

        # Anotação do pico de infectados
        peak_idx = np.argmax(series["I"])
        peak_day = series["t"][peak_idx]
        peak_val = series["I"][peak_idx] / POPULATION * 100
        ax.annotate(f"Pico: {peak_val:.1f}%",
                    xy=(peak_day, peak_val),
                    xytext=(peak_day + 8, peak_val + 6),
                    arrowprops=dict(arrowstyle="->", color="#888888", lw=0.6),
                    fontsize=8, color="#333333",
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="#CCCCCC", alpha=0.9))

        if ax == axes[0]:
            ax.legend(loc="upper right", fontsize=8, framealpha=0.9)

    axes[0].set_ylabel("Proporção da população (%)", fontsize=10)
    fig.suptitle("Dinâmica da Hepatite A sob diferentes estratégias de vacinação",
                 fontsize=13, fontweight='medium', y=1.02)
    fig.tight_layout()
    fig.savefig(save_path, dpi=200, bbox_inches='tight')
    plt.close(fig)

def plot_infectious_curve(scenarios_dict, save_path):
    """
    Gráfico único comparando apenas a curva de infectados de todos os cenários.
    """
    setup_style_apple()
    fig, ax = plt.subplots(figsize=(8, 5))

    for label, series in scenarios_dict.items():
        color = SCENARIO_COLORS.get(label, "#333333")
        ax.plot(series["t"], series["I"], label=label, color=color, linewidth=2.5, alpha=0.85)
        # Anotação do pico
        peak_idx = np.argmax(series["I"])
        peak_day = series["t"][peak_idx]
        peak_val = series["I"][peak_idx]
        ax.annotate(f"{peak_val:,.0f}",
                    xy=(peak_day, peak_val),
                    xytext=(peak_day + 5, peak_val + peak_val*0.03),
                    arrowprops=dict(arrowstyle="->", color=color, lw=0.8),
                    fontsize=8, color=color,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor=color, alpha=0.8))

    ax.set_xlabel("Dias", fontsize=11)
    ax.set_ylabel("Número de infectados", fontsize=11)
    ax.set_title("Comparação do efeito da temporização da vacinação\nna curva de infectados",
                 fontsize=12, fontweight='medium')
    ax.grid(True, alpha=0.3, linestyle='--', linewidth=0.5)
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax.set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(save_path, dpi=200, bbox_inches='tight')
    plt.close(fig)

# =============================================================================
# Principal
# =============================================================================
def main():
    os.makedirs("results", exist_ok=True)
    os.makedirs("figures", exist_ok=True)

    print("Executando simulações...")
    baseline = run_baseline()
    early = run_vaccination(start_day=0, daily_rate=0.01)
    child = run_vaccination(start_day=7, daily_rate=0.01)
    late = run_vaccination(start_day=60, daily_rate=0.01)

    # Dicionário com os cenários
    early_scenarios = {
        "Sem vacinação": baseline,
        "Vacinação dia 0": early,
    }
    plot_scenario_comparison(early_scenarios, "figures/scenario_comparison_early.png")

    late_scenarios = {
        "Vacinação dia 7": child,
        "Vacinação dia 60": late,
    }
    plot_scenario_comparison(late_scenarios, "figures/scenario_comparison_late.png")

    plot_infectious_curve(scenarios, "figures/infectious_curve.png")

    print("\nResumo dos cenários (população = {:,}):".format(POPULATION))
    print("-" * 70)
    for name, series in scenarios.items():
        metrics = compute_metrics(series, POPULATION)
        print(f"{name:18s} | pico = {metrics['peak_infectious']:>10,.0f} "
              f"(dia {metrics['peak_day']:>5.1f}) | ataque = {metrics['attack_rate']*100:5.1f}% "
              f"| vacinados = {metrics['vaccinated_fraction']*100:5.1f}%")

    print("\nArquivos gerados em 'results/' e 'figures/'.")

if __name__ == "__main__":
    main()