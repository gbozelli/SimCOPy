# %% [markdown]
# # 01: Fibra óptica
#
# A fibra muda o sinal de várias formas ao mesmo tempo: ela atenua, alarga os pulsos, mistura as polarizações e gera frequências novas. Se ligarmos tudo de uma vez e a saída vier errada, não dá pra saber qual efeito está errado.
# Por isso, aqui vamos ver um efeito por vez:
#
# - Fibra sem nenhum efeito
# - Atenuação
# - Dispersão cromática
# - PMD
# - Efeito Kerr (SPM, sóliton, XPM e FWM)
# - Todos os efeitos juntos
#
# A equação completa da fibra não tem solução exata, mas a maioria dos efeitos isolados tem. Então, em cada seção, zeramos os outros termos da equação e comparamos a simulação com a conta feita à mão. Nos gráficos, a linha é a equação e os círculos são a simulação.

# %% [markdown]
# ## Equação da fibra
#
# O sinal óptico é descrito pela envoltória $A(z, T)$, com $z$ a distância e $T$ o tempo. Esse tempo anda junto com o pulso, então o atraso da propagação não aparece nos gráficos. Com duas polarizações, a envoltória tem duas partes, $A_x$ e $A_y$, e segue a equação de Manakov [1, Eq. 2.6.18] [2]:
#
# $$
# \frac{\partial \mathbf{A}}{\partial z} =
# \underbrace{-\frac{\alpha}{2}\mathbf{A}}_{\text{atenuação}}
# \;\underbrace{-\;\frac{i\beta_2}{2}\frac{\partial^2 \mathbf{A}}{\partial T^2}}_{\text{dispersão}}
# \;+\;\underbrace{i\gamma\,\tfrac{8}{9}\left(|A_x|^2+|A_y|^2\right)\mathbf{A}}_{\text{efeito Kerr}}
# \;+\;\text{PMD}
# $$
#
# O fator 8/9 existe porque a polarização gira muito rápido ao longo da fibra, e o efeito Kerr só enxerga a média. As equações do Agrawal para o efeito Kerr são de uma polarização só, sem esse fator. Para comparar com elas, desligamos o 8/9, e conferimos esse fator separadamente.
#
# | Seção | Atenuação | Dispersão | Kerr | PMD |
# |---|---|---|---|---|
# | Sem efeitos | | | | |
# | Atenuação | ✓ | | | |
# | Dispersão cromática | | ✓ | | |
# | PMD | | | | ✓ |
# | SPM | ✓ | | ✓ | |
# | Sóliton | | ✓ | ✓ | |
# | XPM e FWM | ✓ | ✓ | ✓ | |
# | Todos juntos | ✓ | ✓ | ✓ | ✓ |
#
# ### Sinal da frequência
#
# O Agrawal escreve a portadora como $e^{-i\omega_0 t}$, e a FFT do NumPy usa o sinal contrário. Por isso, uma frequência positiva na FFT está, na verdade, abaixo da portadora. Nos gráficos daqui, a frequência já está corrigida: positivo é mais azul (frequência maior que a da portadora), e negativo é mais vermelho.

# %%
import numpy as np
import matplotlib.pyplot as plt
from simcopy.plotting import apply_style
apply_style()          # estilo das figuras: guia de figuras do TCC (src/simcopy/plotting.py)

from simcopy.core.signal import TimeGrid
from simcopy.core.units import (beta2_from_dispersion, gamma_from_n2, db_per_m_to_np_per_m,
                                frequency_to_wavelength)
from simcopy.kernels.tx.pulse_shaping import root_raised_cosine_response
from simcopy.kernels.link.fiber.ssfm import FiberKernelParams, propagate

# fibra padrão: todas as seções usam esses valores, e zeram o que não interessa
f0 = 193.1e12                                          # frequência central [Hz]
wavelength = frequency_to_wavelength(f0)               # [m]
beta2 = beta2_from_dispersion(16e-6, wavelength)       # 16 ps/(nm·km) -> [s²/m]
gamma = gamma_from_n2(2.6e-20, 80e-12, wavelength)     # [1/(W·m)]
alpha = db_per_m_to_np_per_m(0.2e-3)                   # 0,2 dB/km -> [1/m]

print(f"comprimento de onda: {wavelength*1e9:.1f} nm")
print(f"beta2: {beta2*1e27:.2f} ps²/km")
print(f"gamma: {gamma*1e3:.3f} 1/(W·km)")
print(f"alpha: {alpha*1e3:.4f} 1/km")

def centered_grid(n_samples, sampling_rate):
    """Grade de tempo com t = 0 no centro da janela"""
    return TimeGrid(sampling_rate=sampling_rate, n_samples=n_samples,
                    t0=-(n_samples // 2) / sampling_rate)

def fiber(length, beta2=0.0, gamma=0.0, alpha=0.0, manakov=False, **pmd):
    """Fibra sem nenhum efeito, a menos que ele seja pedido"""
    return FiberKernelParams(length=length, beta2=beta2, gamma=gamma, alpha_np=alpha,
                             manakov=manakov, **pmd)

def gaussian(t, width, power=1.0, chirp=0.0):
    """Pulso gaussiano (Agrawal, Eq. 2.4.10)"""
    return np.sqrt(power) * np.exp(-(1 + 1j * chirp) * t**2 / (2 * width**2))

def rms_width(t, field):
    """Largura do pulso. Na gaussiana, é o próprio T0"""
    power = np.abs(field)**2
    center = np.sum(t * power) / np.sum(power)
    return np.sqrt(2 * np.sum((t - center)**2 * power) / np.sum(power))

def max_error(expected, simulated):
    """Maior diferença entre os dois campos (amplitude e fase), dividida pelo pico"""
    return np.max(np.abs(simulated - expected)) / np.max(np.abs(expected))

def energy(field):
    return np.sum(np.abs(field)**2)

def spectrum(field, grid):
    """Potência em cada frequência óptica, da mais vermelha para a mais azul"""
    order = np.argsort(grid.optical_frequency)
    power = np.abs(np.fft.fft(field))**2
    return grid.optical_frequency[order], power[order]

def to_db(power, reference=None):
    reference = np.max(power) if reference is None else reference
    return 10 * np.log10(power / reference + 1e-30)

# grade e pulso usados na maioria das seções
grid = centered_grid(n_samples=2**12, sampling_rate=2e12)
t = grid.time
T0 = 20e-12                                            # largura do pulso [s]
pulse = gaussian(t, T0)

# %% [markdown]
# ## Fibra sem efeitos
#
# Se todos os termos são zero, a saída precisa ser igual à entrada. Parece óbvio, mas é um bom primeiro teste: a fibra vai para a frequência e volta para o tempo a cada passo, e um erro aqui apareceria em todas as outras seções.
# Vamos usar dois pulsos: a gaussiana, que aparece nas equações do Agrawal, e a raiz do cosseno levantado, que é usada no transmissor coerente.

# %%
rrc = np.fft.fftshift(np.fft.ifft(root_raised_cosine_response(grid.freq, 20e9, 0.2)))
pulses = {"gaussiana": pulse,
          "raiz do cosseno levantado": rrc / np.abs(rrc).max()}

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for name, field in pulses.items():
    output = propagate(field[None, :], grid.omega, fiber(100e3), max_step=5e3, max_phase_deg=0.5)[0]
    line, = ax[0].plot(t * 1e12, np.abs(field)**2)
    ax[0].plot(t[::6] * 1e12, np.abs(output[::6])**2, "o", mfc="none", color=line.get_color())
    f, power = spectrum(field, grid)
    ax[1].plot(f * 1e-9, to_db(power), label=name)
    print(f"{name}: diferença entre entrada e saída = {max_error(field, output):.1e}")

ax[0].set(xlim=(-150, 150), xlabel="T [ps]", ylabel="|A|² [u.a.]", title="(a) entrada (linha) e saída (círculos)")
ax[1].set(xlim=(-60, 60), ylim=(-60, 20), xlabel="f [GHz]", ylabel="espectro [dB]",
          title="(b) espectro")
ax[1].legend(loc="upper center", ncols=2)
plt.tight_layout()
plt.show()

# %% [markdown]
# A diferença é da ordem de $10^{-14}$, que é só o arredondamento do computador. A saída é igual à entrada.
# No espectro, a raiz do cosseno levantado ocupa uma faixa bem definida, e não passa dela. Por isso ela é usada para colocar canais próximos um do outro. O preço são as oscilações no tempo.

# %% [markdown]
# ## Atenuação
#
# Ligando só a atenuação, a potência cai de forma exponencial com a distância [1, Eq. 2.5.2]:
#
# $$P(z) = P(0)\,e^{-\alpha z}$$
#
# Em dB, isso vira uma reta: com 0,2 dB/km, perdemos 20 dB em 100 km. O formato do pulso não muda, só a altura.

# %%
distances = np.linspace(0, 150e3, 16)                  # [m]

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
_, along = propagate(pulse[None, :], grid.omega, fiber(150e3, alpha=alpha), positions=distances, max_step=5e3, max_phase_deg=0.5)
for k, color in zip([0, 5, 10], ["blue", "red", "green"]):
    z = distances[k]
    ax[0].plot(t * 1e12, np.abs(pulse)**2 * np.exp(-alpha * z), color=color,
               label=f"z = {z*1e-3:.0f} km")
    ax[0].plot(t[::8] * 1e12, np.abs(along[k][0, ::8])**2, "o", mfc="none", color=color)

for loss, color in zip([0.15, 0.20, 0.25], ["blue", "red", "green"]):      # [dB/km]
    _, along = propagate(pulse[None, :], grid.omega,
                         fiber(150e3, alpha=db_per_m_to_np_per_m(loss * 1e-3)), positions=distances, max_step=5e3, max_phase_deg=0.5)
    simulated = 10 * np.log10([energy(a) / energy(pulse) for a in along])
    ax[1].plot(distances * 1e-3, -loss * distances * 1e-3, color=color,
               label=f"{loss:.2f} dB/km".replace(".", ","))
    ax[1].plot(distances * 1e-3, simulated, "o", mfc="none", color=color)
    print(f"{loss:.2f} dB/km: maior diferença = {np.max(np.abs(simulated + loss*distances*1e-3)):.1e} dB")

ax[0].set(xlim=(-60, 60), xlabel="T [ps]", ylabel="|A|² [W]", title="(a) pulso ao longo da fibra")
ax[1].set(xlabel="z [km]", ylabel="P(z)/P(0) [dB]", title="(b) três coeficientes de atenuação")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# Os círculos caem em cima das retas. O resultado não depende do tamanho do passo, porque a atenuação de cada passo é calculada com a exponencial exata.

# %% [markdown]
# ## Dispersão cromática
#
# Cada frequência viaja com uma velocidade diferente. Um pulso tem várias frequências, então umas chegam antes e outras depois, e o pulso alarga.
# Na frequência, a dispersão só muda a fase de cada componente. O quanto de cada frequência existe no pulso continua igual:
#
# $$\tilde A(z,\omega) = \tilde A(0,\omega)\,e^{i\beta_2\omega^2 z/2}$$
#
# Para o pulso gaussiano, sabemos a largura em qualquer distância [1, Eq. 2.4.17]:
#
# $$\frac{T_1}{T_0} = \sqrt{\left(1+\frac{C\beta_2 z}{T_0^2}\right)^2+\left(\frac{\beta_2 z}{T_0^2}\right)^2},
# \qquad L_D = \frac{T_0^2}{|\beta_2|}$$
#
# $L_D$ é o comprimento de dispersão: a distância em que ela começa a pesar. $C$ é o chirp, que diz se a frequência do pulso já varia ao longo dele na entrada.
# Sem chirp, o pulso sempre alarga. Com chirp, ele pode encolher antes de alargar, se $C$ e $\beta_2$ tiverem sinais opostos. Esse caso é importante para o teste: sem chirp, um $\beta_2$ com sinal trocado daria exatamente a mesma largura, e não veríamos o erro.

# %%
L_D = T0**2 / abs(beta2)
print(f"comprimento de dispersão: {L_D*1e-3:.1f} km")

def gaussian_after_dispersion(t, width, z, beta2, chirp=0.0):
    """Pulso gaussiano depois de uma distância z (Agrawal, Eq. 2.4.16)"""
    q = 1 + (chirp - 1j) * beta2 * z / width**2
    return np.exp(-(1 + 1j * chirp) * t**2 / (2 * width**2 * q)) / np.sqrt(q)

fig, ax = plt.subplots(2, 2, figsize=(10, 7.6))

# (a) pulso em várias distâncias
for z, color in zip([0.5, 1, 2], ["blue", "red", "green"]):                # em L_D
    expected = gaussian_after_dispersion(t, T0, z * L_D, beta2)
    output = propagate(pulse[None, :], grid.omega, fiber(z * L_D, beta2=beta2), max_step=5e3, max_phase_deg=0.5)[0]
    ax[0, 0].plot(t * 1e12, np.abs(expected)**2, color=color, label=f"z = {z} $L_D$".replace(".", ","))
    ax[0, 0].plot(t[::10] * 1e12, np.abs(output[::10])**2, "o", mfc="none", color=color)
    print(f"z = {z} L_D: erro = {max_error(expected, output):.1e}")
ax[0, 0].plot(t * 1e12, np.abs(pulse)**2, color="black", label="entrada")
ax[0, 0].set(xlim=(-120, 120), xlabel="T [ps]", ylabel="|A|² [u.a.]", title="(a) pulso ao longo da fibra")

# (b) largura pela distância, com e sem chirp
z = np.linspace(0, 2, 100) * L_D
points = np.linspace(0, 2, 9) * L_D
for chirp, color in zip([-2, 0, 2], ["blue", "red", "green"]):
    expected = np.sqrt((1 + chirp * beta2 * z / T0**2)**2 + (beta2 * z / T0**2)**2)
    _, along = propagate(gaussian(t, T0, chirp=chirp)[None, :], grid.omega,
                         fiber(2 * L_D, beta2=beta2), positions=points, max_step=5e3, max_phase_deg=0.5)
    ax[0, 1].plot(z / L_D, expected, color=color, label=f"C = {chirp}")
    ax[0, 1].plot(points / L_D, [rms_width(t, a[0]) / T0 for a in along], "o", mfc="none", color=color)
ax[0, 1].set(xlabel="$z/L_D$", ylabel="$T_1/T_0$", title="(b) largura do pulso")

# (c) espectro e fase em z = L_D
output = propagate(pulse[None, :], grid.omega, fiber(L_D, beta2=beta2), max_step=5e3, max_phase_deg=0.5)[0]
f, power_in = spectrum(pulse, grid)
_, power_out = spectrum(output, grid)
ax[1, 0].plot(f * 1e-9, power_in / power_in.max(), color="blue", label="entrada")
ax[1, 0].plot(f[::4] * 1e-9, power_out[::4] / power_in.max(), "o", mfc="none", color="red", label="saída")
ax[1, 0].set(xlim=(-40, 40), xlabel="f [GHz]", ylabel="espectro [u.a.]", title="(c) espectro em $z = L_D$")

# (d) dois pulsos vizinhos
separation = 4 * T0
def two_pulses(z):
    return (gaussian_after_dispersion(t - separation / 2, T0, z, beta2)
            + gaussian_after_dispersion(t + separation / 2, T0, z, beta2))
for z, color in zip([0, 1, 3], ["black", "red", "green"]):
    ax[1, 1].plot(t * 1e12, np.abs(two_pulses(z * L_D))**2, color=color, label=f"z = {z} $L_D$")
    if z > 0:
        output = propagate(two_pulses(0)[None, :], grid.omega, fiber(z * L_D, beta2=beta2), max_step=5e3, max_phase_deg=0.5)[0]
        ax[1, 1].plot(t[::10] * 1e12, np.abs(output[::10])**2, "o", mfc="none", color=color)
ax[1, 1].set(xlim=(-200, 200), xlabel="T [ps]", ylabel="|A|² [u.a.]", title="(d) dois pulsos vizinhos")

for a in ax.flat:
    a.legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# O que dá pra ver:
#
# - O pulso alarga e fica mais baixo com a distância, mas a energia é a mesma (a)
# - Com $C = 2$, o pulso encolhe até 45% da largura inicial em $z = 0{,}4\,L_D$, e só depois alarga. Com $C = -2$ ele só alarga (b)
# - O espectro da saída é igual ao da entrada. A dispersão não cria frequências novas, só muda a fase das que já existem (c)
# - Dois pulsos que começam separados se encontram no caminho (d). É a interferência entre símbolos, que a fibra compensadora ou o DSP precisam desfazer

# %% [markdown]
# ## PMD
#
# A fibra real não é perfeitamente circular, e por isso as duas polarizações viajam com velocidades um pouco diferentes. O atraso entre elas é o DGD. Além disso, o eixo dessa diferença muda ao longo da fibra, de forma aleatória.
# No simcopy, a fibra é dividida em seções curtas, do tamanho do comprimento de correlação (50 m aqui). Cada passo atrasa uma polarização em relação à outra, e depois gira a polarização para um lado sorteado.
#
# A polarização pode ser desenhada como um ponto na superfície de uma esfera, a esfera de Poincaré. As coordenadas são os parâmetros de Stokes:
#
# $$S_1 = \frac{|A_x|^2-|A_y|^2}{S_0}, \qquad S_2 = \frac{2\,\mathrm{Re}(A_xA_y^*)}{S_0}, \qquad S_3 = \frac{-2\,\mathrm{Im}(A_xA_y^*)}{S_0}, \qquad S_0 = |A_x|^2+|A_y|^2$$
#
# Como a PMD só gira a polarização, o ponto anda pela esfera, mas nunca sai da superfície dela.
# Para existir PMD, o sinal precisa ter as duas polarizações. Com uma só, não há atraso entre elas.

# %%
pmd_coefficient = 0.5e-12 / np.sqrt(1e3)               # 0,5 ps/√km, exagerado para aparecer no gráfico
correlation_length = 50.0                              # [m]
step = 1e3                                             # passo da simulação [m]

def pmd_fiber(length):
    return fiber(length, pmd_coefficient=pmd_coefficient, correlation_length=correlation_length)

def stokes(x, y):
    """Parâmetros de Stokes, divididos pela potência"""
    return np.array([np.abs(x)**2 - np.abs(y)**2, 2 * np.real(x * np.conj(y)),
                     -2 * np.imag(x * np.conj(y))]) / (np.abs(x)**2 + np.abs(y)**2)

short_pulse = gaussian(t, 5e-12)
dp_pulse = np.vstack([short_pulse, short_pulse]) / np.sqrt(2)              # linear a 45 graus
distances = np.arange(0, 101) * step
output, along = propagate(dp_pulse, grid.omega, pmd_fiber(100e3), rng=np.random.default_rng(7),
                          max_step=step, positions=distances, max_phase_deg=0.5)

# polarização da portadora em cada distância, e de cada frequência na saída
carrier = np.array([stokes(*np.fft.fft(a, axis=1)[:, 0]) for a in along])
X, Y = np.fft.fft(output, axis=1)
band = np.abs(X)**2 + np.abs(Y)**2 > 0.01 * np.max(np.abs(X)**2 + np.abs(Y)**2)
by_frequency = stokes(X[band], Y[band])

print(f"maior distância até a superfície da esfera: {np.max(np.abs(np.linalg.norm(by_frequency, axis=0) - 1)):.1e}")
print(f"diferença de energia: {abs(energy(output) / energy(dp_pulse) - 1):.1e}")

fig = plt.figure(figsize=(10, 4.8))
ax = [fig.add_subplot(1, 2, 1, projection="3d"), fig.add_subplot(1, 2, 2, projection="3d")]
u, v = np.mgrid[0:2 * np.pi:40j, 0:np.pi:20j]
for a in ax:
    a.plot_wireframe(np.cos(u) * np.sin(v), np.sin(u) * np.sin(v), np.cos(v), color="0.85", lw=0.4)
    a.scatter(*carrier[0], color="black", s=40, label="entrada")
    a.set(xlabel="$S_1$", ylabel="$S_2$", zlabel="$S_3$", box_aspect=(1, 1, 1))
points = ax[0].scatter(*carrier[1:].T, c=distances[1:] * 1e-3, s=12)
fig.colorbar(points, ax=ax[0], shrink=0.6, pad=0.12, label="z [km]")
ax[0].set_title("(a) portadora a cada 1 km")
points = ax[1].scatter(*by_frequency, c=grid.optical_frequency[band] * 1e-9, cmap="coolwarm", s=12)
fig.colorbar(points, ax=ax[1], shrink=0.6, pad=0.12, label="f [GHz]")
ax[1].set_title("(b) cada frequência na saída")
ax[0].legend()
plt.show()

# %% [markdown]
# Em (a), a polarização da portadora está em um lugar diferente a cada quilômetro, e os pontos se espalham pela esfera inteira.
# Em (b), todas as frequências entraram no ponto preto, mas saíram em pontos diferentes, formando uma curva. Isso acontece por causa do atraso: quanto maior o DGD e a banda do sinal, mais comprida é a curva. Por isso a PMD pesa mais em taxas altas, e por isso o DSP não consegue corrigi-la com um giro só.

# %% [markdown]
# ### Tamanho do DGD
#
# O DGD é aleatório: cada fibra sorteada tem um valor. O que conseguimos prever é o valor RMS, que cresce com a raiz da distância [1, Eq. 2.3.17]:
#
# $$\mathrm{DGD}_{rms} = D_{PMD}\sqrt{L}$$
#
# Ele cresce com a raiz, e não com a distância, porque as seções não somam sempre para o mesmo lado: às vezes uma desfaz um pouco do atraso da outra.
# Os valores sorteados seguem uma distribuição de Maxwell [3]. Para conferir, simulamos várias fibras e medimos o DGD de cada uma. A medida compara a matriz da fibra em duas frequências vizinhas.

# %%
def measure_dgd(length, n_fibers):
    """DGD de várias fibras sorteadas [s]"""
    spacing, n = 1.25e9, 64                            # grade curta, pois só o DGD interessa
    omega = 2 * np.pi * np.fft.fftfreq(n, 1 / (n * spacing))
    dgd = []
    for seed in range(n_fibers):
        jones = np.empty((n, 2, 2), dtype=complex)     # o que a fibra faz com cada polarização
        for k in range(2):
            impulse = np.zeros((2, n), dtype=complex)
            impulse[k, 0] = 1.0
            output = propagate(impulse, omega, pmd_fiber(length),
                               rng=np.random.default_rng(10_000 + seed), max_step=step, max_phase_deg=0.5)
            jones[:, :, k] = np.fft.fft(output, axis=1).T
        values = np.linalg.eigvals(np.linalg.solve(jones[0], jones[1]))
        dgd.append(abs(np.angle(values[0] / values[1])) / (2 * np.pi * spacing))
    return np.array(dgd)

lengths = np.array([1e3, 2e3, 5e3, 10e3, 20e3, 50e3, 100e3])
samples = [measure_dgd(length, 100) for length in lengths]
rms = np.array([np.sqrt(np.mean(s**2)) for s in samples])
for length, value in zip(lengths, rms):
    print(f"L = {length*1e-3:5.0f} km: DGD rms = {value*1e12:.3f} ps, "
          f"equação = {pmd_coefficient*np.sqrt(length)*1e12:.3f} ps")

dgd_20km = measure_dgd(20e3, 400) * 1e12                                   # [ps]
scale = pmd_coefficient * np.sqrt(20e3) / np.sqrt(3) * 1e12
x = np.linspace(0, 8, 200)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for length, s in zip(lengths, samples):
    ax[0].loglog(np.full(s.size, length * 1e-3), s * 1e12, ".", ms=3, color="0.7")
ax[0].loglog(lengths * 1e-3, pmd_coefficient * np.sqrt(lengths) * 1e12, color="blue", label="equação")
ax[0].loglog(lengths * 1e-3, rms * 1e12, "o", mfc="none", color="red", label="RMS de 100 fibras")
ax[0].set(xlabel="L [km]", ylabel="DGD [ps]", title="(a) DGD pela distância")
ax[1].hist(dgd_20km, bins=25, density=True, color="0.8", label="400 fibras de 20 km")
ax[1].plot(x, np.sqrt(2 / np.pi) * x**2 / scale**3 * np.exp(-x**2 / (2 * scale**2)), color="blue",
           label="distribuição de Maxwell")
ax[1].set(xlabel="DGD [ps]", ylabel="densidade [1/ps]", title="(b) distribuição do DGD")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# O valor RMS segue a equação, e a distribuição é a de Maxwell.
# Em 1 km, todas as fibras deram o mesmo DGD, e os pontos cinzas ficaram um em cima do outro. Isso não é da fibra, é da simulação: com um passo de 1 km, a fibra inteira coube em um passo só, e não houve sorteio para somar. O DGD só vira aleatório com vários passos. Por isso, quando a PMD está ligada, o componente da fibra usa pelo menos 10 passos.

# %% [markdown]
# ## Efeito Kerr
#
# O índice de refração da fibra aumenta um pouco com a potência da luz. Então a própria luz muda a velocidade com que ela viaja, e ganha fase com isso. Diferente dos efeitos anteriores, esse não é linear: dobrar a potência dobra a fase.
#
# ### Automodulação de fase (SPM)
#
# Primeiro vamos desligar a dispersão. A fase que cada instante do pulso ganha depende só da potência naquele instante [1, Eq. 2.6.14]:
#
# $$\phi_{NL}(T) = \gamma\,P(T)\,L_{eff}, \qquad L_{eff} = \frac{1-e^{-\alpha L}}{\alpha}$$
#
# $L_{eff}$ é o comprimento efetivo. Como a potência cai com a distância, quase toda a fase é ganha no começo da fibra.

# %%
length = 100e3
effective_length = (1 - np.exp(-alpha * length)) / alpha
print(f"comprimento efetivo: {effective_length*1e-3:.1f} km, em uma fibra de {length*1e-3:.0f} km")

near = np.abs(t) < 3 * T0                              # só onde o pulso existe
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for power, color in zip([0.1, 0.4], ["blue", "red"]):  # [W]
    field = gaussian(t, T0, power)
    phase = gamma * np.abs(field)**2 * effective_length
    expected = field * np.exp(-alpha * length / 2 + 1j * phase)
    output = propagate(field[None, :], grid.omega, fiber(length, gamma=gamma, alpha=alpha), max_step=5e3, max_phase_deg=0.5)[0]
    simulated = np.unwrap(np.angle(output[near] / field[near]))
    label = f"{power*1e3:.0f} mW"
    ax[0].plot(t[near] * 1e12, phase[near], color=color, label=label)
    ax[0].plot(t[near][::6] * 1e12, simulated[::6], "o", mfc="none", color=color)
    f, power_out = spectrum(output, grid)
    ax[1].plot(f * 1e-9, to_db(power_out), color=color, label=f"saída, {label}")
    print(f"{label}: fase máxima = {phase.max():.2f} rad, erro = {max_error(expected, output):.1e}")

f, power_in = spectrum(pulse, grid)
ax[1].plot(f * 1e-9, to_db(power_in), "--", color="black", label="entrada")
ax[0].set(xlabel="T [ps]", ylabel=r"$\phi_{NL}$ [rad]", title="(a) fase ganha na fibra")
ax[1].set(xlim=(-150, 150), ylim=(-50, 25), xlabel="f [GHz]", ylabel="espectro [dB]", title="(b) espectro")
ax[0].legend()
ax[1].legend(loc="upper center")
plt.tight_layout()
plt.show()

# mesma potência total, agora dividida em duas polarizações e com o fator 8/9
field = gaussian(t, T0, 0.1)
output = propagate(np.vstack([field, field]) / np.sqrt(2), grid.omega,
                   fiber(length, gamma=gamma, alpha=alpha, manakov=True), max_step=5e3, max_phase_deg=0.5)
peak = np.argmax(np.abs(field))
ratio = np.angle(output[0][peak] / field[peak]) / (gamma * 0.1 * effective_length)
print(f"fase com duas polarizações / fase com uma: {ratio:.4f} (8/9 = {8/9:.4f})")

# %% [markdown]
# A fase tem o mesmo formato do pulso, e a potência quatro vezes maior deu uma fase quatro vezes maior. No tempo, o formato do pulso não muda. Já no espectro aparecem frequências que não existiam na entrada, o contrário do que acontece na dispersão.
# Para entender de onde elas vêm, podemos olhar o espectro de cada pedaço do pulso (espectrograma). A frequência que cada instante ganha é a variação da fase [1, Eq. 2.4.12]:
#
# $$\delta f(T) = -\frac{1}{2\pi}\frac{\partial\phi_{NL}}{\partial T}$$

# %%
field = gaussian(t, T0, 0.4)
distances = np.linspace(0, length, 41)
output, along = propagate(field[None, :], grid.omega, fiber(length, gamma=gamma, alpha=alpha),
                          positions=distances, max_step=5e3, max_phase_deg=0.5)

# espectro de cada pedaço do pulso
centers = t[::8]
pieces = np.array([spectrum(output[0] * np.exp(-((t - c) / 8e-12)**2), grid)[1] for c in centers])
# espectro do pulso inteiro em cada distância
evolution = np.array([spectrum(a[0], grid)[1] for a in along])
shift = -np.gradient(gamma * np.abs(field)**2 * effective_length, t) / (2 * np.pi)

near = np.abs(t) < 2 * T0
fig, ax = plt.subplots(1, 2, figsize=(10, 4), sharey=True, layout="constrained")
image = ax[0].pcolormesh(centers * 1e12, f * 1e-9, to_db(pieces).T, vmin=-40, shading="auto", rasterized=True)
ax[0].plot(t[near] * 1e12, shift[near] * 1e-9, "w--", label="equação")
ax[1].pcolormesh(distances * 1e-3, f * 1e-9, to_db(evolution).T, vmin=-40, shading="auto", rasterized=True)
fig.colorbar(image, ax=ax, label="[dB]")
ax[0].set(xlim=(-80, 80), ylim=(-150, 150), xlabel="T [ps]", ylabel="f [GHz]",
          title="(a) espectro de cada pedaço do pulso")
ax[1].set(xlabel="z [km]", title="(b) espectro ao longo da fibra")
ax[0].legend(labelcolor="white", loc="upper left")
for a in ax:
    a.grid(False)
plt.show()

# %% [markdown]
# Na subida do pulso (antes do pico), a frequência cai para o vermelho. Na descida, ela vai para o azul. As frequências novas são essas.
# Em (b), o espectro alarga rápido no começo e depois para, porque a potência já caiu e não há mais fase para ganhar.

# %% [markdown]
# ### Kerr com dispersão: o sóliton
#
# Agora ligamos a dispersão junto com o efeito Kerr. Na fibra padrão ($\beta_2 < 0$), a dispersão deixa a frente do pulso mais azul, e o efeito Kerr deixa a frente mais vermelha. Um trabalha contra o outro, e o pulso alarga menos. Se $\beta_2$ fosse positivo, os dois trabalhariam juntos, e o pulso alargaria mais.
# Existe um pulso em que os dois efeitos se cancelam exatamente, o sóliton [1, Eq. 9.2.8]. O formato dele é uma secante hiperbólica, com uma potência certa:
#
# $$A(z,T) = \sqrt{P_0}\,\mathrm{sech}\!\left(\frac{T}{T_0}\right)e^{iz/(2L_D)},\qquad P_0 = \frac{|\beta_2|}{\gamma T_0^2}$$
#
# Ele atravessa a fibra sem mudar de forma, desde que não haja perda.

# %%
soliton_power = abs(beta2) / (gamma * T0**2)
print(f"potência do sóliton: {soliton_power*1e3:.1f} mW")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))

# (a) a mesma gaussiana em três fibras
field = gaussian(t, T0, soliton_power)
distances = np.linspace(0, 4, 17) * L_D
cases = {"só dispersão": fiber(4 * L_D, beta2=beta2),
         "Kerr e beta2 negativo": fiber(4 * L_D, beta2=beta2, gamma=gamma),
         "Kerr e beta2 positivo": fiber(4 * L_D, beta2=-beta2, gamma=gamma)}
for (name, parameters), color in zip(cases.items(), ["black", "blue", "red"]):
    _, along = propagate(field[None, :], grid.omega, parameters, max_step=L_D / 200, positions=distances, max_phase_deg=0.5)
    width = [rms_width(t, a[0]) / T0 for a in along]
    ax[0].plot(distances / L_D, width, "o-", mfc="none", color=color, label=name)
    print(f"{name}: o pulso alargou {width[-1]:.1f} vezes")

# (b) o sóliton
soliton = np.sqrt(soliton_power) / np.cosh(t / T0)
expected = soliton * np.exp(1j * 5 / 2)                # depois de 5 L_D
output = propagate(soliton[None, :], grid.omega, fiber(5 * L_D, beta2=beta2, gamma=gamma),
                   max_step=L_D / 400, max_phase_deg=0.5)[0]
without_kerr = propagate(soliton[None, :], grid.omega, fiber(5 * L_D, beta2=beta2), max_step=5e3, max_phase_deg=0.5)[0]
ax[1].plot(t * 1e12, np.abs(expected)**2 * 1e3, color="blue", label="equação")
ax[1].plot(t[::10] * 1e12, np.abs(output[::10])**2 * 1e3, "o", mfc="none", color="red",
           label="com Kerr, 5 $L_D$")
ax[1].plot(t * 1e12, np.abs(without_kerr)**2 * 1e3, "--", color="black", label="sem Kerr, 5 $L_D$")
print(f"sóliton: erro depois de 5 L_D = {max_error(expected, output):.1e}")

ax[0].set(xlabel="$z/L_D$", ylabel="$T_1/T_0$", title="(a) largura da gaussiana")
ax[1].set(xlim=(-150, 150), xlabel="T [ps]", ylabel="|A|² [mW]", title="(b) sóliton")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# O sóliton sai igual depois de 5 $L_D$, e sem o efeito Kerr o mesmo pulso se espalha.
# O erro aqui é maior que o das seções anteriores, e não é mais só arredondamento. A simulação aplica a dispersão e o efeito Kerr separadamente, um depois do outro, e na fibra os dois acontecem juntos. Quanto menor o passo, menor é esse erro. Vamos medir isso na última seção.

# %% [markdown]
# ### Modulação de fase cruzada (XPM)
#
# Com mais de um canal na fibra, cada canal também ganha fase por causa da potência dos outros [1, Eq. 2.6.16]:
#
# $$\phi_j = \gamma L_{eff}\Big(P_j + 2\sum_{m\neq j}P_m\Big)$$
#
# O fator 2 diz que a potência dos outros canais pesa o dobro da potência do próprio canal.
# Para ver isso, usamos dois lasers contínuos, separados por 200 GHz: um forte, de 100 mW, e um fraco, de 1 mW. O fraco quase não muda a própria fase, então quase tudo o que ele ganha vem do forte.

# %%
tone_grid = centered_grid(n_samples=2**10, sampling_rate=1.024e12)         # 1 GHz entre frequências

def tone(frequency, power):
    """Laser contínuo, com a frequência em relação à portadora"""
    return np.sqrt(power) * np.exp(-2j * np.pi * frequency * tone_grid.time)

def tone_field(field, frequency):
    """Amplitude e fase do campo em uma frequência só"""
    k = np.argmin(np.abs(tone_grid.optical_frequency - frequency))
    return np.fft.fft(field)[k] / tone_grid.n_samples

strong, weak = 100e-3, 1e-3                            # [W]
f_strong, f_weak = 100e9, -100e9                       # [Hz]
field = tone(f_strong, strong) + tone(f_weak, weak)
distances = np.linspace(0, 100e3, 41)
L_eff = (1 - np.exp(-alpha * distances)) / alpha

def tones_along(beta2):
    """Fase não linear dos dois lasers e potência do fraco, em cada distância"""
    _, along = propagate(field[None, :], tone_grid.omega, fiber(100e3, beta2=beta2, gamma=gamma, alpha=alpha),
                         max_step=200.0, positions=distances, max_phase_deg=0.5)
    phases = []
    for frequency in (f_strong, f_weak):
        ratio = np.array([tone_field(a[0], frequency) / tone_field(field, frequency) for a in along])
        ratio *= np.exp(-0.5j * beta2 * (2 * np.pi * frequency)**2 * distances)        # tira a fase da dispersão
        phases.append(np.unwrap(np.angle(ratio)))
    return phases, np.array([abs(tone_field(a[0], f_weak))**2 for a in along])

(phase_strong, phase_weak), power_weak = tones_along(beta2)
_, power_weak_no_dispersion = tones_along(0.0)
expected_strong = gamma * L_eff * (strong + 2 * weak)
expected_weak = gamma * L_eff * (weak + 2 * strong)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(distances * 1e-3, expected_weak, color="red", label="laser fraco")
ax[0].plot(distances[::2] * 1e-3, phase_weak[::2], "o", mfc="none", color="red")
ax[0].plot(distances * 1e-3, expected_strong, color="blue", label="laser forte")
ax[0].plot(distances[::2] * 1e-3, phase_strong[::2], "o", mfc="none", color="blue")
ax[0].set(xlabel="z [km]", ylabel=r"$\phi_{NL}$ [rad]", title="(a) fase de cada laser")
without_gain = weak * np.exp(-alpha * distances)
ax[1].plot(distances * 1e-3, power_weak / without_gain, color="blue", label="com dispersão")
ax[1].plot(distances * 1e-3, power_weak_no_dispersion / without_gain, "--", color="black", label="sem dispersão")
ax[1].set(xlabel="z [km]", ylabel="potência / potência esperada", title="(b) potência do laser fraco")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()
print(f"laser fraco: {phase_weak[-1]:.3f} rad, equação = {expected_weak[-1]:.3f} rad")
print(f"laser forte: {phase_strong[-1]:.3f} rad, equação = {expected_strong[-1]:.3f} rad")
print(f"sem dispersão, o laser fraco fica {power_weak_no_dispersion[-1] / without_gain[-1]:.1f} vezes mais forte")

# %% [markdown]
# O laser fraco ganha o dobro da fase do forte, como a equação diz. A diferença do laser fraco para a equação é de 0,3%.
# Em (b) aparece outro efeito. Sem dispersão, o laser fraco sai com mais potência do que deveria, porque o forte está passando energia para ele. Isso é a mistura de quatro ondas, e é a causa dessa diferença de 0,3%.

# %% [markdown]
# ### Mistura de quatro ondas (FWM)
#
# Dois lasers, em $f_1$ e $f_2$, também criam luz em frequências onde não havia nada, como $2f_1 - f_2$ e $2f_2 - f_1$. Em um sistema WDM com canais igualmente espaçados, essas frequências novas caem em cima dos outros canais.
# A potência criada em $2f_1 - f_2$, com os dois lasers na mesma potência $P$, é [1, Eq. 6.3.17]:
#
# $$P_F = \eta\,(\gamma L)^2 P^3 e^{-\alpha L},\qquad
# \eta = \left|\frac{1-e^{-(\alpha+i\Delta k)L}}{(\alpha+i\Delta k)L}\right|^2,\qquad
# \Delta k = \beta_2\,[2\pi(f_2-f_1)]^2$$
#
# $\eta$ é a eficiência, e depende da dispersão. Sem dispersão, as ondas andam juntas e a luz nova só se acumula. Com dispersão, elas perdem o passo, e o que foi criado em um trecho é desfeito no trecho seguinte.

# %%
f1, f2 = -25e9, 25e9                                   # [Hz]
f_new = 2 * f1 - f2

def fwm_power(z, beta2, power):
    """Potência criada em 2·f1 - f2 (Agrawal, Eq. 6.3.17)"""
    x = (alpha + 1j * beta2 * (2 * np.pi * (f2 - f1))**2) * z
    return np.abs((1 - np.exp(-x)) / x)**2 * (gamma * z)**2 * power**3 * np.exp(-alpha * z)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))

# (a) todas as frequências criadas, com lasers fortes
field = tone(f1, 20e-3) + tone(f2, 20e-3)
output = propagate(field[None, :], tone_grid.omega, fiber(20e3, gamma=gamma), max_step=100.0, max_phase_deg=0.5)[0]
f, power = spectrum(output / tone_grid.n_samples, tone_grid)
ax[0].vlines(f * 1e-9, -100, 10 * np.log10(power * 1e3 + 1e-30), color="blue")
ax[0].set(xlim=(-260, 260), ylim=(-100, 25), xlabel="f [GHz]", ylabel="potência [dBm]",
          title="(a) dois lasers de 20 mW, 20 km")

# (b) potência criada pela distância, com lasers de 1 mW
field = tone(f1, 1e-3) + tone(f2, 1e-3)
z = np.linspace(100, 50e3, 400)
points = np.linspace(2e3, 50e3, 13)
for b2, name, color in [(0.0, "sem dispersão", "blue"), (beta2, "com dispersão", "red")]:
    _, along = propagate(field[None, :], tone_grid.omega, fiber(50e3, beta2=b2, gamma=gamma, alpha=alpha),
                         max_step=100.0, positions=points, max_phase_deg=0.5)
    simulated = np.array([abs(tone_field(a[0], f_new))**2 for a in along])
    ax[1].semilogy(z * 1e-3, fwm_power(z, b2, 1e-3) * 1e3, color=color, label=name)
    ax[1].semilogy(points * 1e-3, simulated * 1e3, "o", mfc="none", color=color)
    print(f"{name}: em 50 km, {simulated[-1]*1e3:.1e} mW (equação: {fwm_power(50e3, b2, 1e-3)*1e3:.1e} mW)")
ax[1].set(ylim=(1e-9, 1e-2), xlabel="z [km]", ylabel="potência criada [mW]", title="(b) potência em $2f_1 - f_2$")
ax[1].legend(loc="upper right")
plt.tight_layout()
plt.show()

# %% [markdown]
# Em (a), só dois lasers entraram, nas duas linhas mais altas. Todas as outras foram criadas na fibra: as novas frequências também se misturam com as antigas, e criam mais.
# Em (b), a dispersão diminui muito a potência criada, e faz ela subir e descer com a distância. Por isso a FWM pesa pouco na fibra padrão, e pesa muito em uma fibra com dispersão perto de zero.

# %% [markdown]
# ### FWM entre pulsos
#
# Lasers contínuos estão sempre um em cima do outro. Com pulsos, a luz nova só é criada enquanto os pulsos se sobrepõem.
# Dois canais em frequências diferentes viajam com velocidades diferentes, por causa da dispersão. A distância entre eles muda de acordo com $|\beta_2|\,2\pi\,\Delta f$. Então, se o pulso mais lento sair na frente, o mais rápido o alcança no meio da fibra e passa por ele.
# Vamos montar esse caso: dois pulsos de 20 mW, separados por 200 ps e por 100 GHz, sem perda.

# %%
f1, f2 = -50e9, 50e9                                   # [Hz]. Na fibra padrão, o mais azul é mais rápido
delay = 200e-12                                        # [s]
red_pulse = gaussian(t + delay / 2, T0, 20e-3) * np.exp(-2j * np.pi * f1 * t)      # sai na frente
blue_pulse = gaussian(t - delay / 2, T0, 20e-3) * np.exp(-2j * np.pi * f2 * t)

speed = abs(beta2) * 2 * np.pi * (f2 - f1)             # [s/m]
crossing = delay / speed
print(f"os pulsos se cruzam em {crossing*1e-3:.1f} km")

def band_energy(field, center, half_width):
    power = np.abs(np.fft.fft(field))**2
    return np.sum(power[np.abs(grid.optical_frequency - center) < half_width])

distances = np.linspace(0, 40e3, 81)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for b2, name, color in [(beta2, "com dispersão (se cruzam)", "red"), (0.0, "sem dispersão (não se cruzam)", "black")]:
    _, along = propagate((red_pulse + blue_pulse)[None, :], grid.omega, fiber(40e3, beta2=b2, gamma=gamma),
                         max_step=100.0, positions=distances, max_phase_deg=0.5)
    created = np.array([band_energy(a[0], 2 * f1 - f2, 15e9) for a in along])
    created /= np.sum(np.abs(np.fft.fft(red_pulse + blue_pulse))**2)
    ax[1].semilogy(distances * 1e-3, created, color=color, label=name)
    print(f"{name}: máximo = {created.max():.1e} em {distances[created.argmax()]*1e-3:.1f} km, fim = {created[-1]:.1e}")
    if b2 != 0:
        for k, c in zip([0, np.argmin(np.abs(distances - crossing)), -1], ["blue", "red", "green"]):
            for low, high, style in [(-np.inf, 0, "-"), (0, np.inf, "--")]:     # canal vermelho e canal azul
                keep = (grid.optical_frequency > low) & (grid.optical_frequency <= high)
                channel = np.fft.ifft(np.fft.fft(along[k][0]) * keep)
                ax[0].plot(t * 1e12, np.abs(channel)**2 * 1e3, style, color=c,
                           label=f"z = {distances[k]*1e-3:.1f} km".replace(".", ",") if style == "-" else None)
ax[1].axvline(crossing * 1e-3, color="gray", lw=1)
ax[0].set(xlim=(-400, 400), ylim=(-1, 31), xlabel="T [ps]", ylabel="potência [mW]", title="(a) canal vermelho (cheio) e azul (tracejado)")
ax[1].set(ylim=(1e-14, 1e-2), xlabel="z [km]", ylabel="energia criada / energia total",
          title="(b) energia em $2f_1 - f_2$")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# A energia criada tem o máximo quando os pulsos se cruzam (linha cinza). Depois ela cai cinco ordens de grandeza, pois quase tudo o que foi criado na aproximação é devolvido na separação.
# Sem dispersão, os pulsos nunca se encontram, e quase nada é criado. O pouco que aparece vem da SPM, que alarga o espectro de cada pulso até encostar na faixa que estamos medindo.
# Para esse caso, não temos uma equação para comparar. O que conferimos é a distância do cruzamento.

# %% [markdown]
# ## Todos os efeitos juntos
#
# Com tudo ligado, não existe uma equação que dê o sinal na saída. Mas duas coisas ainda podem ser conferidas:
#
# - A energia: a dispersão, o efeito Kerr e a PMD não tiram nem colocam energia. Então a energia precisa cair só com a atenuação
# - O passo: a fibra do simcopy aplica metade da dispersão, o efeito Kerr, e a outra metade da dispersão. Nesse método, se o passo cai pela metade, o erro precisa cair quatro vezes [4]
#
# Para o passo, comparamos com uma simulação de passo muito pequeno (10 m), e desligamos a PMD. Com ela ligada, mudar o passo muda os sorteios, e as duas fibras não seriam mais a mesma.

# %%
length = 80e3
field = np.vstack([gaussian(t, T0, 20e-3)] * 2) / np.sqrt(2)               # 20 mW, duas polarizações

everything = fiber(length, beta2=beta2, gamma=gamma, alpha=alpha, manakov=True,
                   pmd_coefficient=0.1e-12 / np.sqrt(1e3), correlation_length=correlation_length)
output = propagate(field, grid.omega, everything, rng=np.random.default_rng(3), max_step=step, max_phase_deg=0.5)
print(f"energia: simulação = {energy(output)/energy(field):.10f}, equação = {np.exp(-alpha*length):.10f}")

without_pmd = fiber(length, beta2=beta2, gamma=gamma, alpha=alpha, manakov=True)
# o limite de fase fica desligado, para o passo ser sempre o que pedimos
reference = propagate(field, grid.omega, without_pmd, max_step=10.0, max_phase_deg=1e9)
steps = np.array([4000, 2000, 1000, 500, 250])         # [m]
errors = [max_error(reference, propagate(field, grid.omega, without_pmd, max_step=s, max_phase_deg=1e9))
          for s in steps]
for s, previous, current in zip(steps[1:], errors, errors[1:]):
    print(f"passo de {s} m: erro {previous/current:.2f} vezes menor")

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
ax[0].plot(t * 1e12, np.sum(np.abs(field)**2, axis=0) * 1e3, color="blue", label="entrada")
ax[0].plot(t * 1e12, np.sum(np.abs(output)**2, axis=0) * 1e3 * np.exp(alpha * length), color="red",
           label="saída, sem a perda")
ax[1].loglog(steps, errors[0] * (steps / steps[0])**2, color="blue", label="quatro vezes menor a cada metade")
ax[1].loglog(steps, errors, "o", mfc="none", color="red", label="simulação")
ax[0].set(xlim=(-150, 150), xlabel="T [ps]", ylabel="potência [mW]", title="(a) pulso em 80 km")
ax[1].set_xticks(steps, steps)
ax[1].minorticks_off()
ax[1].set(xlabel="passo [m]", ylabel="erro", title="(b) erro pelo tamanho do passo")
ax[0].legend()
ax[1].legend()
plt.tight_layout()
plt.show()

# %% [markdown]
# A energia bate, e o erro cai quatro vezes a cada metade do passo. Com isso, a fibra pode ser usada nos próximos notebooks.
# As mesmas comparações estão nos testes automáticos do simcopy ('kernels/link/fiber/tests/test_ssfm.py' e 'kernels/link/fiber/tests/test_birefringence.py'), menos a XPM e a FWM, que por enquanto só são conferidas aqui.

# %% [markdown]
# ## Referências
#
# [1] G. P. Agrawal, Sistemas de Comunicação por Fibra Óptica, 4ª ed. (2014): caps. 2 (fibras), 6 (efeitos entre canais) e 9 (sóliton).
#
# [2] D. Marcuse, C. R. Menyuk, P. K. A. Wai, "Application of the Manakov-PMD equation to studies of signal propagation in optical fibers with randomly varying birefringence", J. Lightwave Technol. 15(9), 1735–1746 (1997).
#
# [3] J. P. Gordon, H. Kogelnik, "PMD fundamentals: Polarization mode dispersion in optical fibers", PNAS 97(9), 4541–4550 (2000).
#
# [4] G. P. Agrawal, Nonlinear Fiber Optics, Academic Press: método de Fourier de passo dividido.
