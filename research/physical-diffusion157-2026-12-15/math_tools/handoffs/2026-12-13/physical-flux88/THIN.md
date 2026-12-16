# 两根长轴和两根同长短轴

本页沿用 [FROZEN (46)](FROZEN.md) 的前提。在同一实表上先给出超出固定比例的估计。令 \(s\to\infty\)，两根同长短轴均为 \(s\)，另外两轴 \(y,z\in[s,e^{\alpha s}]\)。长度单位预先固定。记
\[
     l(w)=\sum_L a_L\mathbf 1_{w\in L^3},\qquad
     k_{L'}=\sum_L a_L |L\cap L'|^3 .
\]
\(w=(w_1,w_2,w_3)\) 为 [TRANSVERSE](TRANSVERSE.md) 的标号。核心结论是存在固定 \(\alpha,\eta>0\)，以 \(y\) 为时间时，
\[
 \begin{array}{ll}
  y B_{\rm vac}(s,s,z)=O(e^{-\eta s}),\\
  N(w;y;s,s,z)=l(w)+O(e^{-\eta s}),\\
  \displaystyle \sum_{i>l(w)}
        e^{y[B_{\rm vac}(s,s,z)-E_{w,i}(s,s,z)]}
                              \le C_1e^{-\eta y}.
 \end{array}                                                       \tag{61}
\]
最后一行的指数乘 **\(y\)**；第二行只乘 **\(s\)**。本文只在以一根长轴为时间时使用 (61)，未给出以短轴为时间时的同样结论。

## 1　从倍距整表到任意一根长轴

对每张 \(Z_{L'}\)，都有
\[
            E^{L'}_{k_{L'}+1}(s,s,z)\ge \eta_0>0
                          \qquad (z\ge s\ge s_0).                 \tag{62}
\]
这里 \(z\) 无上限。证明只需[固定一根周期的外幂迭代 (B2)](../../2026-12-12/physical-thermal85/FROZEN.md)中再多固定一根。为避免在有两根短轴时误用紧集常数，给出具体论证。记 \(k=k_{L'}\)，用 [EXTERIOR (42)–(53)](../../2026-12-12/physical-cooling85/EXTERIOR.md) 中的 \(D,\delta,C_k\)。置
\[
        M_s(v)=\max_{1\le i\le2D}\delta(v;s,s,iv).
\]
从 \(v\) 加倍到 \(2v\) 时，前 \(D\) 个指标的上端由 (47) 缩到 \((4k)^{k+1}M_s(v)^2\)。只沿最后一轴作一次 (51) 有限扩张。该证明会在传播轴与最后一轴之间换位，所用到的风险只含横向长度 \(s,s\) 与指标至多 \(D\) 的已知长度，故
\[
          C_kM_s(2v)\le(C_kM_s(v))^2
                     \qquad\text{只要 }C_kM_s(v)<1 .
\]
当 \(s\le v\le2s\)，[FROZEN §3](FROZEN.md) 的紧比例指数尾界给
\(C_kM_s(v)\le e^{-\gamma v}\)，某个 \(\gamma>0\) 对全部充分大的 \(s\) 一致。因 \(D\) 固定，所需紧集可先确定。任取 \(z\ge s\)，从 \(v=z/2^j\in[s,2s]\) 起用有限次加倍，得 \(C_kM_s(z)\le e^{-\gamma z}\)。由 (46) 的概率尾界，在时长 \(z\) 的前 \(k\) 项总概率至少 \(1-O(e^{-\gamma z/k})\)，第一项至少 \(1/(2k)\)。故 \(e^{-zE_{k+1}^{L'}(s,s,z)}=O(e^{-\gamma z/k})\)，即 (62)。有限张表可统一 \(\eta_0\)。

按 [TRANSVERSE §1](TRANSVERSE.md)，三元组非各向同性时，(47) 的相位试向量与本页 (62) 应用于 \(Z_{C,1}\)，给本块首项能量下界 \(\eta_1>0\)。同一论证可用 \(k'\ge k_{C\oplus 0}\)。若三元组各向同性，至少属于一张表 \(L'\)，但此时还需确定该表前 \(k_{L'}\) 个编号在各块中的分配。

## 2　一根指数长轴所用的上界

以下取 \(Z_{L'}\) 或原表。先在 \((r,s,s,z)\) 上令 \(z\) 作时间，取 \(r=s\) 或 \(s/2\)。横截面在固定紧比例内。[FROZEN (46),(49)](FROZEN.md) 及 [PLATEAU (61)](../physical-scale88/PLATEAU.md) 给
\[
     0\le B_{\rm vac}(r,s,s)\le C e^{-\lambda s},
       \qquad E^{L'}_{k_{L'}}(r,s,s)\le C e^{-\lambda s},
\]
且时长 \(s\) 的其余热权和至多 \(C e^{-\lambda s}\)。将 \(\lambda>0\) 在有限张表间统一。故当 \(0<\alpha<\lambda/8\)，
\[
           Z_{L'}(r,s,s,z)=k_{L'}+O(e^{-\lambda s/2})
                      \qquad (s\le z\le e^{\alpha s}).            \tag{63}
\]
同一 \(z\) 在下文变为空间。首指数按单位四维体积压强单调性满足
\[
  0\le y B_{\rm vac}(s,s,z)
     \le (yz/s) B_{\rm vac}(s,s,s)=O(e^{-\lambda s/2}).            \tag{64}
\]
控制这一步用的是最短边 \(s\) 上的压强，不能只把真空指数各自丢掉后交换两轴。

## 3　沿长轴的尾项与低态标记

把 (63) 重新读为时长 \(s/2,s\)。先由 \(r=s/2\) 得同一横截面上普通和全部辅助真空归一迹有界。故在时长 \(y\ge s\)，去掉前 \(k_{L'}\) 项后的尾和至多 \(C e^{-\eta_0 y/2}\)，只用 (62)。在 \(y=s\) 再用 (63) 及 (64)，得
\[
             \sum_{i\le k_{L'}} (1-e^{-s E_i^{L'}})
                                       \le C e^{-\lambda' s}
\]
其中 \(\lambda'>0\) 可先取 \(\min(\lambda,\eta_0)/3\)。减小 \(\alpha<\lambda'/4\)，便可把所有这些项的时间延到 \(y\le e^{\alpha s}\)，总损失仍为指数小量。

上述 \(k_{L'}\) 个低根与其余根之间有固定分隔。例如取阈值 \(\eta_0/2\)。在每个块中，低于该阈值的根数沿 \(z\in[s,e^{\alpha s}]\) 恒定。因为各块正实谱幂和连续、按同一时间单位取全部整数阶即决定谱，且阈值附近没有根，故此整数局部不变。在 \(z=s\) 取值 \(l(w)\)，从而在整个区间取同一值。非各向同性块按第 1 节的 \(\eta_1\) 计，时长 \(s/2\) 的有界性用 [DUAL (28)](../physical-confinement86/DUAL.md)。最后用 (64) 归还真空因子，减小 \(\eta\) 及 \(\alpha\) 即得 (61)。
