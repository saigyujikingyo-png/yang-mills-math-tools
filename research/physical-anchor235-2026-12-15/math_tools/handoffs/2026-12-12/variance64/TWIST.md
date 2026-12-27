# 六个中心通量和同中心压力比较

采用 [CENTER (165)](CENTER.md) 的原群与表示。四个方向 \(0,1,2,3\)，长度 \(n,L_1,L_2,L_3\) 均至少三，时间轴暂取 0。用有限阿贝尔群 \(A\) 作加法系数，扭曲二上链 \(\tau\) 满足 \(d\tau=0\)。普通边仍按概率 Haar 积分。写
\[
       Z_\eta(n)=\int \exp\Big(-\beta\sum_p s(U_p\tau_p)\Big)dU,
                 \qquad [\tau]=\eta\in A^6.                        \tag{182}
\]
下标零始终表示原普通周期配分，包含全部电中心扇区。本页比较这些辅助量时不替换原问题中的群或轨迹。

## 1　常通量代表与正转移

用每个方向对在一张完整坐标二环面上的和作为六个周期。闭性使这些和与平移无关。六周期为零的闭二上链为一上链的上边缘。一个直接的整系数证明如下。在每个周期格圈上，将所有顶点投至同一基点，除末边外的边投为零，末边投为整圈。到第 \(j\) 个顶点的正向基路径给出链同伦，恒等与此投影之差为 \(\partial H+H\partial\)。四圈张量积逐轴使用这一同伦，保留的二循环生成元恰是六张基坐标面。转为上链并以 \(A\) 为系数，六项为零即得正合。同理一上链的类由四个周期确定。若改 \(\tau\) 一个上边缘，逐边平移中心符号保持积分。所以 (182) 只依赖六个周期。

具体代表可对每个 \(i<j\)，在所有 \(ij\) 面中起点的两坐标分别为本轴最后一格的面上设为 \(\eta_{ij}\)，其余取零。以第 0 轴作时间，把三种不含 0 的通量记作 \(m\in A^3\)，三种含 0 的记作 \(e\in A^3\)。每层磁面付相同扭曲 \(m\)，产生正自伴转移 \(T_m\)，含全部 Gauss 投影。电面扭曲只在最后一步。它等于在初片乘一条平坦空间中心一上链，在每根轴的最后一格边上乘该方向的 \(e_i\)。在 \(L^2\) 上的对应酉算子记 \(U_e\)，方向按最后一步电核选定。它保持磁权，交换 Gauss 平均与电卷积，故与 \(T_m\) 对易。因此
\[
 \begin{split}
       Z_{m,e}(n)&=\operatorname{Tr}(U_e T_m^n),\\
       0< Z_{m,e}(n)&\le \operatorname{Tr}T_m^n
                      =Z_{m,0}(n)\le Z_0(n).
 \end{split}                                                       \tag{183}
\]
首个上端从正算子与酉算子取迹得到。最后一步按其余三根轴先后作为转移轴，每次只将含该轴的扭曲置零，得到普通配分。这一步可换轴，因为始终是同一四维整数周期的 Haar 积分。任一方向均无偶数性要求。

## 2　有通量时的原作用矩

以 \(E_\eta\) 表示 (182) 的归一律。对任意固定面集 \(\mathcal P\) 有
\[
 \boxed{\qquad
   \frac{Z_\eta(n)}{Z_0(n)}
         E_\eta \exp\left(\frac\beta2\sum_{p\in\mathcal P}s(U_p\tau_p)\right)
       \le z_\beta^{-|\mathcal P|/2}.
 \qquad}                                                           \tag{184}
\]
不能不付 \(Z_\eta/Z_0\) 就从这里得到每个罕见通量的单独归一上端。

证明沿任何一根轴把 \(\tau\) 变到第 1 节的代表，所读扭曲面及价格随着边平移原样对应。删去该轴任意若干电层中的选定电面，仍可把所有电扭曲写成最后一个酉因子。删面后的常核在平移下也不变。各层有 (168) 的 \(0\preceq T_j\preceq z_\beta^{-k_j}T_m\)，故 Schatten Hölder 加一个范数一的酉因子给
\[
        |\operatorname{Tr}(U_e T_1\cdots T_n)|
                   \le z_\beta^{-\sum k_j} Z_{m,0}(n)
                   \le z_\beta^{-\sum k_j} Z_0(n).
\]
在 \(Z_0^{-1}\exp(-\beta\sum_p s(U_p\tau_p))dU\) 这份同一有限测度上用四次 Hölder，得到 (184)。换轴时相应改写层数。

## 3　物理压力上端可不固定空间磁通量

以下只以第 0 轴表示谱。给 \(0<\lambda\le1\)，令
\[
 \pi_\lambda(e)=\lambda\mathbf1_{\{e=0\}}+(1-\lambda)|A|^{-3},\qquad
 \mathcal Z_\lambda(n)=\sum_{m,e}\pi_\lambda(e) Z_{m,e}(n).
\]
当 \(0<\lambda<1\) 时每个六通量配置都有严格正权。这个权仅依赖三个时间方向的通量。同一 \(\pi_\lambda\) 要在所有时间长度使用。置
\[
 J_{f,n}(h)=f(n-h)+f(n+h)-2f(n),\qquad
       J_0=J_{\log Z_0,n}(h),\quad
       \mathcal J_\lambda=J_{\log\mathcal Z_\lambda,n}(h).
\]
若 \(n-h\ge3\) 且 \(h>0\) 为整数，则
\[
 \boxed{\quad
  0\le J_0\le
  2\log\!\left(1+\frac{|A|^3}{\lambda}
                        (e^{\mathcal J_\lambda/2}-1)\right)
                  \le \frac{|A|^3}{\lambda}\mathcal J_\lambda .
 \quad}                                                            \tag{185}
\]
对点态格步二阶导数有 \((\log Z_0)''(n)\le(|A|^3/\lambda)(\log\mathcal Z_\lambda)''(n)\)，这里两边都在同一截面的谱上延拓。

确实，\(P_{\rm neut}=|A|^{-3}\sum_e U_e\) 为三个电中心通量都中性的正交投影。由 (183)，
\[
 \mathcal Z_\lambda(n)
  =\sum_m\operatorname{Tr}[(\lambda I+(1-\lambda)P_{\rm neut})T_m^n],
        \qquad
 \lambda Z_0(n)\le\mathcal Z_\lambda(n)\le |A|^3 Z_0(n).
\]
第一式给出非负谱权表示。各个 \(T_m\) 使用共同的裸归一，不能逐个除掉不同的真空值。该谱和在 \(m=0\) 处含原完整谱的 \(\lambda\) 倍，剩余也是非负谱和。在 \(n\) 的归一概率中，原谱的混合权 \(w=\lambda Z_0(n)/\mathcal Z_\lambda(n)\ge\lambda/|A|^3\)。对任意谱和 \(f\) 的对数，\(\exp(J_{f,n}(h)/2)\) 等于
\(\sqrt{E e^{hE}\,E e^{-hE}}\)，\(E\) 为格步能量。对两分量按 Cauchy 即得
\[
 e^{\mathcal J_\lambda/2}\ge w e^{J_0/2}+1-w .
\]
整理并用 \((1+x)^c\ge1+cx\) 于 \(c\ge1,\ x\ge0\)，得到 (185)。导数版本用混合方差。

对 \(SU(2)\) 的 \(A=\{\pm I\}\) 可取 \(\lambda=1/2\)，最后系数为 16。可取 \(\lambda=\lambda_R\) 随物理盒变，只要 \(\log(1/\lambda_R)=o(R)\)，则不损失[原相判据 (23)](../arc-pressure62/BAND.md)的指数。若直接取 \(\lambda=0\)，只剩中性投影，已无该混合权下端。任一电中心荷上的非平凡状态都必须先有另一条控制才能这样做。

[有限程商群压力](EFFECTIVE.md)将 \(\mathcal Z_\lambda\) 改写为仅含 \(G/A\) 边的非负局部权和三个通量的软因子，给出原曲率的另一条直接上端。式 (185) 利用真扭曲转移，无需假设局部近似本身反射正。

