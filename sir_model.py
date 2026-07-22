"""
sir_model.py - Modelo SIR com vacinação para Hepatite A

Implementa o modelo compartimental SIR com compartimento V (vacinados)
separado de R (recuperados por infecção). O sistema de EDOs é:

dS/dt = -beta * S * I / N - v(t) * S
dI/dt =  beta * S * I / N - gamma * I
dR/dt =  gamma * I
dV/dt =  v(t) * S

onde v(t) é a taxa de vacinação (per capita) aplicada aos suscetíveis.
N = S + I + R + V é constante.

Referências:
- Cristovão, R. B. (2015). Modelo SIR: Uma Aplicação à Hepatite A. TCC-USP.
- Nunes et al. (2010). Prevalência de infecção pelos vírus das hepatites A, B, C e D
  na demanda de um hospital no Município de Juruti, Pará.
"""

from dataclasses import dataclass, field
from typing import Optional
import numpy as np
from scipy.integrate import solve_ivp


@dataclass
class SIRParams:
    """
    Parâmetros epidemiológicos para o modelo SIR.
    
    Valores calibrados a partir dos dados sorológicos de Juruti (PA):
    - Soroprevalência total: 85,6% -> fração de suscetíveis no equilíbrio s* ≈ 0,144
    - R0 = 1/s* ≈ 6,94
    - Período infeccioso: 45 dias -> gamma = 1/45 ≈ 0,0222 dia⁻¹
    - beta = R0 * gamma ≈ 0,154 dia⁻¹
    """
    r0: float = 6.94
    infectious_period: float = 45.0  # dias

    @property
    def gamma(self) -> float:
        """Taxa de recuperação (1/período infeccioso)."""
        return 1.0 / self.infectious_period

    @property
    def beta(self) -> float:
        """Taxa de transmissão (R0 * gamma)."""
        return self.r0 * self.gamma


@dataclass
class Vaccination:
    """
    Campanha de vacinação com taxa constante aplicada aos suscetíveis.
    
    A vacinação transfere indivíduos de S para V a uma taxa `daily_rate`
    (fração dos suscetíveis restantes vacinados por dia) a partir de `start_day`.
    """
    start_day: float
    daily_rate: float   # fração dos suscetíveis vacinados por dia

    def rate(self, t: float) -> float:
        """Retorna a taxa de vacinação no tempo t (0 antes do início)."""
        return self.daily_rate if t >= self.start_day else 0.0


@dataclass
class SIRModel:
    """
    Modelo SIR com suporte a vacinação (compartimento V separado).
    
    Integra o sistema de EDOs utilizando o método RK45.
    """
    population: float
    params: SIRParams = field(default_factory=SIRParams)
    vaccination: Optional[Vaccination] = None

    def _rhs(self, t: float, y: np.ndarray) -> np.ndarray:
        """Função que define o lado direito das EDOs."""
        S, I, R, V = y
        N = self.population
        beta = self.params.beta
        gamma = self.params.gamma
        v = self.vaccination.rate(t) if self.vaccination else 0.0

        force_infection = beta * S * I / N
        vacc_flow = v * S

        dS = -force_infection - vacc_flow
        dI = force_infection - gamma * I
        dR = gamma * I
        dV = vacc_flow

        return np.array([dS, dI, dR, dV])

    def run(self, t_span_days: float, s0: float, i0: float, dt: float = 0.1) -> dict:
        """
        Integra o modelo de t=0 a t_span_days.

        Parâmetros:
            t_span_days: duração da simulação em dias
            s0: número inicial de suscetíveis
            i0: número inicial de infectados
            dt: passo para avaliação da série temporal

        Retorna:
            dicionário com arrays: t, S, I, R, V
        """
        y0 = np.array([s0, i0, 0.0, 0.0])  # R e V iniciam em 0
        t_eval = np.arange(0.0, t_span_days + dt, dt)

        sol = solve_ivp(
            self._rhs,
            t_span=(0.0, t_span_days),
            y0=y0,
            t_eval=t_eval,
            method="RK45",
            max_step=1.0,
            rtol=1e-8,
            atol=1e-6,
        )
        if not sol.success:
            raise RuntimeError(f"Falha na integração: {sol.message}")

        S, I, R, V = sol.y
        return {"t": sol.t, "S": S, "I": I, "R": R, "V": V}