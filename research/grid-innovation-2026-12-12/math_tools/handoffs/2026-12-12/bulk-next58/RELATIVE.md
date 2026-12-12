# 保留观测带的积分，去掉整带体积因子

这里进一步加强 [SPARSE](SPARSE.md)。只冻结坏孔，两个观测带上的合格坐标继续参与积分。给出一个相对二范数的相关界，使全空间的计数不再乘上衰减项。主要用 [SWAP §1–2](SWAP.md) 的符号分解、[SKELETON §3–6](SKELETON.md) 的实坐标及 [SPARSE §1](SPARSE.md) 的高密集排除。第 1–5 节只涉及有限格。

## 1　新结论

在四维骨架的范围 \(4\le s\le c_*\beta^{1/16}\) 下，取
\[
 h_s=\left\lceil C_p s^{29/2}\log(2+\beta)\right\rceil .             \tag{63}
\]
也可在本页单独取 \(s=2,3\)。对两组细时间带距离 \(n\ge h_s\) 的有界读数 \(A,B\)，记
\(\sigma_A^2=E\operatorname{Var}(A\mid\mathcal Q)\)，\(\sigma_B\) 同理。则
\[
 \boxed{\quad
 E|\operatorname{Cov}(A,B\mid\mathcal Q)|
 \le C e^{-cn/s^{5/2}}\sigma_A\sigma_B
                  +\|A\|_\infty\|B\|_\infty o_R(a^p) .
 \quad}                                                           \tag{64}
\]
允许另外依赖 \(\mathcal Q\)。因而 [SKELETON (30)](SKELETON.md) 和 [HEAT (48)](HEAT.md) 中的 \(n_s\) 可以替为 \(h_s\)。若 \(b\ge 2h_s+2\)、\(\Delta=O_R(ba)\)，则主费用为
\[
           O_R(a\,s^{29}\log^2(2+\beta)/b).
                                                                    \tag{65}
\]
在 \(s\le\beta^{1/30}\) 时可以用 \(b=\lceil\beta\rceil\)，在整个 (28) 范围内可用 \(b=\lceil\beta^2\rceil\)，两者都给 \(o_R(a)\)。该结论不需要先删去任意低频或只保留有限阶输入。

以下用粗胞长度
\[
          r_0=s^{3/2},\qquad N=\lceil A_p s^{12}\rceil,\qquad
          D=\lceil C_* r_0\log(2+\beta)\rceil
\]
并用 \(m\) 表示两组观测带在粗层上的距离。若 (63) 常数足够大，则 \(m\ge n/(2s)-1\ge 100 (N+2)D\)。以下的 \(\beta^K\) 总表示某个固定幂，允许逐式增大，所有这类幂均来自 \(s,N,D,r_0\)、每胞坐标数和局部 Hessian 界。没有 \(L\) 的幂进入这些常数。

## 2　仅保留坏孔为符号

给定 \(\mathcal Q\) 取两份独立样本。按距离 \(D\) 连接两份并集中的坏胞，将每个分支的距离 1 邻域也包含在内，各为一个孔。**不**把观测带并入孔。仅在 [SPARSE (58)](SPARSE.md) 成立时继续，否则最后用 [SPARSE (59)](SPARSE.md) 支付。每个孔有少于 \(N\) 个原坏点和至多 \(3^4N\) 个位置，任意两个孔相距至少 \(D-2\)。

按 [SWAP §1](SWAP.md) 逐孔将两份冻结数据当作无序一对，保留孔的交换符号 \(\eta=(\eta_i)\)。固定粗场及这一轨道后，符号律记为 \(\pi\)，权重 \(e^{V(\eta)}\) 是两份自由积分的乘积。给定符号，记两份自由坐标的联合条件律为 \(\gamma_\eta\)，它是两个凸盒律的乘积，分别用该符号指派的冻结边界。开盒积分域与 \(\eta\) 无关。冻结的参考 Haar 因子及纯孔面权对两份的乘积均与 \(\eta\) 无关，因为不可能有一张面同时接触两个不同孔。符号同时反转保留 \(\pi\)，两份自由积分互换。若孔数据重合，仍按两种指派各计一次。

令
\[
 f=A^{(1)}-A^{(2)},\quad g=B^{(1)}-B^{(2)},\quad
 u(\eta)=E_{\gamma_\eta} f,\quad v(\eta)=E_{\gamma_\eta} g .
\]
\(u,v\) 对整个符号反转为奇，故都在 \(\pi\) 下中心化。若带内读数也使用未冻结的树框架，可先把它们按独立 Haar 积分。因为两组带不交，这保持 \(E_{\gamma_\eta}f\bar g\)，且不增加两边二范数。冻结树框架随各孔交换。以下对这个固定轨道写
\[
             \|f\|_{\rm orb}^2=E_\pi E_{\gamma_\eta}|f|^2 .
\]
需要证明的轨道内估计为
\[
     |E_\pi E_{\gamma_\eta} f\bar g|
            \le C\beta^K e^{-cm/r_0}\|f\|_{\rm orb}\|g\|_{\rm orb}.
                                                                    \tag{66}
\]

记 \(b_{ij}\) 是符号对数权混合差的上界。从 [SKELETON §5](SKELETON.md) 的边界插值及 [SWAP §3](SWAP.md) 的行和估计，取对称 \(b_{ij}\) 且 \(b_{ii}=0\)，有
\[
    \sup |\delta_i\delta_j V|\le b_{ij},\qquad
           \max_i\sum_j e^{c_1 d(i,j)/r_0} b_{ij}\le1/2 .             \tag{67}
\]
所有孔现在都是小孔，所以这一界对全部符号成立。这里及以下 \(d\) 是粗胞周期距离，孔间取两集合的最短距离。

## 3　自由区的二范数相关

给定任一符号，只读两组观测带自由变量的任意二范数函数 \(f,g\) 满足
\[
 |\operatorname{Cov}_{\gamma_\eta}(f,g)|
    \le C s^{5/2} e^{-cm/r_0}
              \sqrt{\operatorname{Var}_{\gamma_\eta} f
                    \operatorname{Var}_{\gamma_\eta} g}.             \tag{68}
\]
说明为何右端不需要读数导数。先加 [KERNEL §4](KERNEL.md) 的逐坐标屏障，令 \(H=H_0+B_0\)，光滑部分满足
\(\lambda I\preceq H_0\preceq C\beta I\)，其中 \(\lambda=c\beta s^{-5}\)，\(B_0\) 是非负对角屏障 Hessian。上界来自原每边有限邻接及小角 Haar 因子。用 \(D_z\) 表自由导数，\(\mathcal L=D_z^*D_z\)。先令 \(f,g\) 光滑。取紧支撑 \(a_j\) 使
\(\mathcal L a_j\to f-Ef\)，写 \(Y=D_z a_j\)。按细边起点到第一观测带所占粗胞的距离取
\(w=\exp(c's^{-5/2}\operatorname{dist}_{\rm fine})\)，在第一带上的权为一。用 [KERNEL §4](KERNEL.md) 同一加权分部积分和紧支撑极限，
\[
 \|w D_zY\|_2^2+\tfrac12\lambda\|wY\|_2^2
            +E\langle wY,B_0wY\rangle
 \le \operatorname{Re}\langle w^2Y,D_z f\rangle+o_j(1)
 =\operatorname{Var} f+o_j(1).
\]
第一项的权乘在 \(Y\) 的分量指标。最后的等式因为 \(w=1\) 在 \(D_z f\) 的支撑上，且 \(\langle Y,D_z f\rangle=\langle\mathcal L a_j,f\rangle\)。

令 \(J_B\) 是投到第二带所读自由坐标的确定对角投影。由 [BARRIER (12)](../coherent-gauss56/BARRIER.md)，
\[
 \|D_z^*(J_B Y)\|_2^2
  \le \|D_z(J_B Y)\|_2^2+C\beta\|J_B Y\|_2^2+
                          E\langle J_B Y,B_0J_B Y\rangle
  \le C(1+\beta/\lambda)e^{-2cm/r_0}
                                  (\operatorname{Var} f+o_j(1)).
\]
在第二带上细距离至少 \(s(m-1)\)。配 \(g-Eg\)，先取 \(j\) 极限，再去掉屏障，即得 (68)。最后逐个带边缘律用光滑函数逼近。该证明对空自由区直接取零。

## 4　远孔影响的平方和

定义 \(I_A\) 为距第一带所占粗胞集合不超过 \(m/8\) 的所有孔，\(I_B\) 类似。这里只用外部几何确定距离。对任一符号函数 \(u=E_{\gamma_\eta}f\)，有
\[
       \|u-E_\pi[u\mid\eta_{I_A}]\|_{2,\pi}^2
                     \le C\beta^K e^{-cm/r_0}\|f\|_{\rm orb}^2 .    \tag{69}
\]
关键是避免把整带各位置的影响上确界直接求和。

固定符号 \(\eta\)。对远孔 \(i\notin I_A\) 将符号翻转为 \(\eta^i\)，取两份自由坐标中第一带所占的全部分量，记其边缘密度比为
\[
                 R_i=\frac{d\gamma_{\eta^i}^{\,A}}
                                {d\gamma_\eta^{\,A}} .
\]
因为孔 \(i\) 完全在带外，翻转对第一带的读数表达式本身没有影响。带内已冻结的其余孔值保持。故
\[
       u(\eta^i)-u(\eta)
                = E_{\gamma_\eta}[(f-E_{\gamma_\eta} f)(R_i-1)] .
                                                                    \tag{70}
\]
这里的 \(R_i\) 也视作整个自由空间上的函数。

取第一带内一个粗胞 \(x\)，对其中所有自由坐标取梯度。边缘积分只需把第一带坐标固定，积分其余自由坐标。按 [SKELETON (35)–(36)](SKELETON.md) 的证明，将孔 \(i\) 中与自由区接触的两份合格边界各自插值到交换值，得到
\[
        \sup\|D_x\log R_i\|\le C\beta^K e^{-c d(x,i)/r_0} .           \tag{71}
\]
具体而言，边缘归一化分母不依赖带内坐标。积分中没有同时涉及 \(i,x\) 的细面，混合导数是两个局部作用导数的协方差。再固定任意带内实坐标只将 (35) 限制到其余分量，开盒与加权估计不变。孔的合格边界插值总长度至多 \(Cs^2\alpha\sqrt{|i|}\)，两份合起来仍为固定幂。只有完全冻结且不接触自由区的因子可能涉及不合格边界，它们在边缘归一化中相消。若余区为空，混合导数直接为零。

将 (71) 乘每胞实盒直径 \(Cs^2\alpha\) 后对 \(x\) 求和。每孔至多 \(3^4N\) 个位置，对每个位置求周期格指数和为 \(O((1+r_0)^4)\)。由于 \(d(x,i)>m/8\)，得到
\(\operatorname{osc}\log R_i\le C\beta^K e^{-cm/r_0}\le\log2\)，最后可在 (63) 取足够大常数。因 \(E_{\gamma_\eta}R_i=1\)，故 \(R_i\le2\)，而 \(D_x R_i\) 满足 (71) 的两倍上界。

令 \(T_{xi}=\sup\|D_x R_i\|\)，只取远孔和第一带内的自由坐标。按固定孔对 \(x\) 求和仍有上述指数界。按固定 \(x\) 对 \(i\) 求和时，各孔互不交，可把到孔最近位置的指数上界换为对全体孔位置的指数和。故两种行列和均至多 \(C\beta^K e^{-cm/r_0}\)。由矩阵 Schur 界，对任意数值 \(a_i\) 有
\[
 \left\|\sum_{i\notin I_A}a_i(R_i-1)\right\|_{2,\gamma_\eta}^2
 \le \lambda^{-1} E_{\gamma_\eta}
        \left\| D_z\sum_i a_i R_i\right\|^2
 \le C\beta^K e^{-cm/r_0}\sum_i|a_i|^2 .                            \tag{72}
\]
第一步是 (35) 给出的凸盒 Poincaré，按第 3 节同样去掉屏障。此处所有 \(R_i\) 都在**同一个** \(\gamma_\eta\) 下估计。对偶 (72) 后用 (70)，
\[
       \sum_{i\notin I_A}|u(\eta^i)-u(\eta)|^2
               \le C\beta^K e^{-cm/r_0}\operatorname{Var}_{\gamma_\eta} f .
                                                                    \tag{73}
\]

还需一个符号方差界。固定任意一组符号，剩余 \(k\) 个符号的均匀单点热浴核在 Hamming Lipschitz 半范数上至多收缩至 \(1-1/(2k)\)。确实从只差一点 \(i\) 的两状态出发，各自用同一均匀选点和同一均匀随机数。选中 \(i\) 时完全接合，选中 \(j\ne i\) 时额外不合概率至多 \(b_{ji}\)，由 (67) 的列和即得。有限可逆热浴核的每个非常数特征函数都有非零 Lipschitz 半范数，故谱隙至少 \(1/(2k)\)。由其单点方差 Dirichlet 形式，
\[
 \operatorname{Var}(u\mid\eta_{I_A})
 \le 2\sum_{i\notin I_A}E[\operatorname{Var}_i u\mid\eta_{I_A}]
 \le \tfrac12\sum_{i\notin I_A}E[|u(\eta^i)-u(\eta)|^2\mid\eta_{I_A}].
\]
当没有剩余符号时左端为零。结合 (73) 得 (69)。

## 5　两组近孔符号的最大相关

两近孔组互不相交，因为任一小孔的直径至多 \(2ND\)，而两带相隔 \(m\)。从 \(I_A\) 到 \(I_B\) 的任意孔路径有
\[
                          \sum d(i,j)\ge m/100 .                    \tag{74}
\]
证明沿用 [SPARSE §2](SPARSE.md)。去掉重复回路，取两端孔中各一个距对应带至多 \(m/8\) 的位置，二者至少相距 \(3m/4\)。若孔间步长总和 \(l<m/100\)，则各小孔的原坏点总数 \(h\) 满足 \(3m/4\le l+2Dh\)，所以 \(h\ge N\)。以至多 \(2l/D<h\) 个辅助位置将这些原坏点连通，违反 (58)。

考虑给定 \(\eta_{I_A}\) 后其余符号的条件分布。对两组只差一个 \(i\in I_A\) 的边界，取 [SWAP §2](SWAP.md) 的平稳热浴耦合，在剩余符号上的失配概率 \(z_j\) 满足
\[
                   z_j\le b_{ji}+\sum_{k\notin I_A} b_{jk}z_k .
\]
展开几何级数，对 \(j\in I_B\) 求和。由 (74) 每条路径的总长至少 \(m/100\)，而加权矩阵 (67) 的列和至多 \(1/2\)。故
\[
                         \sum_{j\in I_B} z_j\le e^{-cm/r_0} .
\]
因而从 \(I_B\) 上的函数到 \(I_A\) 上的条件期望算子，在 Hamming Lipschitz 半范数上收缩至 \(e^{-cm/r_0}\)。反向也成立。两个算子在各自的边缘二范数下互为伴随。复合后的非常数特征值由相同半范数至多为 \(e^{-2cm/r_0}\)，故原二组符号的最大相关至多 \(e^{-cm/r_0}\)。若任一组为空，中心化条件期望为零。这一步对任意阶符号输入都成立，未把多点输入的逐点差平方和反向当作自身方差的上界常数。

现在对 \(E_\pi u\bar v\)，先分别用 (69) 限于近孔组，再用上述最大相关。对 \(E_\pi\operatorname{Cov}_{\gamma_\eta}(f,g)\) 用 (68) 和 Cauchy。两部分合计得到 (66)。

## 6　回到原律

在给定粗场下，对每一个稀疏轨道用 (66)，其余用差的点态上界。对所有轨道及粗场积分，用 Cauchy 和
\(E|A^{(1)}-A^{(2)}|^2=2\sigma_A^2\)，另一端相同。由 (59) 的失效概率及 \(m\ge n/(2s)-1\)，得 (64)，其中固定幂 \(\beta^K\) 已由 (63) 吸收到指数内。此处无需指定每个粗场条件律都含相同比例的坏数据。两份的未条件边缘始终是原 Wilson 律。

最后对相隔 \(h_s\) 的两缝片读数使用 (64)，将协方差主项按两方差算术平均吸收到左端。像 [TRANSFER §2](TRANSFER.md) 一样先得到
\[
    \sum_{j<b} E\operatorname{Var}(H'_j\mid\mathcal Q)
                \le C h_s\Delta+C b M_{\rm bd}^2o_R(a^p).
\]
对相邻片带的平均，近时协方差用两方差平均，远时用 (64)。指数核的每行和至多 \(C s^{5/2}\le C h_s\)，例外项除以 \(b^2\) 后仍为 \(M_{\rm bd}^2o_R(a^p)\)。得到 (65) 及其截断、任意有界时间权和空间平移谱版本。这里只使用反向鞅的差预算与原始时间支撑，未把轨道内条件均值当成新的鞅。
