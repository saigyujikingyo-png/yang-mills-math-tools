# 用高阶时间差在原 Wilson 圆上读取一个正能窗

取任意两个固定物理时距 \(0<h_0<h_1\)，设 \(w(h)\) 在 \((h_0,h_1)\) 严格为正、在外面为零，\(0\le w\le1\)，并关于 \(\log h\) 为 Lipschitz 函数。在普通四维 Wilson 周期律上，对同一重整化局域词作 \(n\) 阶时间差，配对中两词带的近端空隙取 \(r+2nh\)，其中 \(r>0\) 固定。沿固定周期先细化、再扩盒的原次序，可让 \(n=n(P)\to\infty\)。其平方反射配对在 \(h\) 上的加权积分，除以一个显式量级 \(16^{-n}/\sqrt n\)，极限正好是该词在
\[
                  I=\big(\log 2/h_1,\;\log 2/h_0\big)
\]
内的一个正谱读数。对每个固定词，上述量级的上界已由 Wilson 热正性和原分离点估计给出。若稠密词在同一窗上各自达到该量级的**小 \(o\)**，则指定相的质量下界为 \(\log 2/h_0\)。此处仍缺少真实弱裸耦合格族上的小 \(o\) 估计。[十月原格族与两个极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L65-L82) · [定阶差分的正热谱](thermal_spectral.md)

## 有限圆的两种热跃迁

设时间圆有 \(N\) 步，\(P=Na\)，\(B\) 是在 \(b\) 步时间带上按完整 Wilson 作用积分所得的带核，包含原标签、测试、重整化和时间链接。嵌入带的物理宽度 \(ab\) 保持有界。\(T\) 为正转移，\(Z=\operatorname{Tr} T^N\)。取 \(k\) 步作差，暂记 \(h=ak\)，取 \(r=a l>0\) 为参考缓冲。递推 \(D_0=B\)，\(D_{j+1}=T^kD_j-D_jT^k\)。\(D_n\) 的带宽为 \(b+nk\)。定义
\[
 G_{n,a,P}(h)= Z^{-1}\operatorname{Tr}\!\left(
 T^{l+2nk}D_n T^{N-2b-l-4nk}D_n^*\right).                    \tag{1}
\]
取 \(l\) 偶数及原偶周期，(1) 是条件于两张相对端片后，该时间差条件均值的普通平方范数。两张端片围成的半圆在时间差带的两侧分别有 \((l+2nk)/2\)、\((N-2b-l-4nk)/2\) 个空步，互补半圆含反射共轭带。复的非自伴词同样适用。[原测试的反射和倍增](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L95-L116) · [两端片的条件均值](local_word_midpoint.md) · [物理场归一化](wall_fields.md)

取 \(T\) 的非零本征值 \(\lambda_i=e^{-aE_i}\)。对 \(E_i<E_j\) 以 \(E=E_j-E_i\) 为自变量，分别赋予下列两种正质量，再对能级对相加，得 \(\mu_+,\mu_-\)。
\[
   d\mu_+: Z^{-1}\lambda_i^{N-2b}e^{-rE}|B_{ji}|^2,
   \qquad d\mu_-: Z^{-1}\lambda_i^{N-2b}e^{-rE}|B_{ij}|^2 .
\]
\(D_n\) 的矩阵元为 \((\lambda_i^k-\lambda_j^k)^n B_{ij}\)，故 \(n\ge1\) 时等能跃迁严格消失，两侧正缓冲消去转移的零本征值。令 \(v=P-2ab-2r-4nh\)，逐项展开得
\[
  G_{n,a,P}(h)=\int(1-e^{-hE})^{2n}
        \big[e^{-2nhE}\,d\mu_+(E)+e^{-vE}\,d\mu_-(E)\big].       \tag{2}
\]
\(\mu_+\) 的总质量由间隙 \(r\) 的未差分 \(B\) 配对上控，\(\mu_-\) 的总质量由同一间隙的未差分 \(B^*\) 配对上控。两者分别满足 \(\|\mu_+\|\le U_F,\ \|\mu_-\|\le U_F\)。这个共同上端只用固定物理分离的原词。原构造的分离点矩界给出对充分细格距及所有足够大原周期一致的有限 \(U_F\)，不同词可取不同常数。即使 \(n\) 随周期增长，\(U_F\) 仍不随 \(n\) 或 \(h\) 增长。[原分离矩的一致量词](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L44-L52) · [实际族满足此界](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L42-L62)

若 \(P\ge 2ab+2r+8nh_1\)，则 \(v\ge4nh\)。乘 \(16^n\) 后，第二弧每个能级对的谱乘子至多为
\[
     \max_{0\le x\le1}[4x^2(1-x)]^{2n}=(16/27)^{2n},           \tag{3}
\]
最大点在 \(x=2/3\)。此界已包含反向热跃迁的全部端态，\(B\) 和 \(B^*\) 可以有不同的矩阵元。

## 关于时间步长的正权积分

令 \(u_*=\log 2\)，\(K_n(u)=[4e^{-u}(1-e^{-u})]^{2n}\)，并定义
\[
 c_n=\int_0^\infty K_n(u)\frac{du}{u},\qquad
 W_n(E)=c_n^{-1}\int w(h)K_n(hE)\frac{dh}{h},\qquad W_n(0)=0 .     \tag{4}
\]
对 \(E>0\) 换元 \(u=hE\) 给出 \(0\le W_n(E)\le1\)，且
\[
 c_n\sim\frac{1}{\log2}\sqrt{\frac{\pi}{2n}},\qquad
 \sup_{E\ge0}|W_n(E)-w(u_*/E)|=O_w(n^{-1/2}),                    \tag{5}
\]
在 \(E=0\) 将目标函数续为零。具体地，\(4e^{-u}(1-e^{-u})=1-(2e^{-u}-1)^2\)，在 \(u_*\) 的展开为 \(1-(u-u_*)^2+O(|u-u_*|^3)\)。固定小邻域内有高斯上界，置 \(z=\sqrt{2n}(u-u_*)\) 给出 (5) 的首式。邻域外的底数上确界为 \(q<1\)，可留下 \(K_1(u)\) 作 \((1+|\log(u/u_*)|)du/u\) 的可积支配，余下因子至多 \(q^{2n-2}\)。同一估计给 \(c_n^{-1}\int|\log(u/u_*)|K_n(u)du/u=O(n^{-1/2})\)。用 \(|w(u/E)-w(u_*/E)|\le\operatorname{Lip}_{\log}(w)|\log(u/u_*)|\) 得第二式。这一一致性允许有限周期的热谱随 \(P\) 任意移动。

记实际扫描量为
\[
          A_{a,P}=\int_{h_0}^{h_1}w(h)G_{n,a,P}(h)\,dh/h .          \tag{6}
\]
有限格将 \(h\) 向下取成整格步，将 \(r\) 取成最邻近的正偶数个格步。对每个固定 \(P\)，\(n=n(P)\) 固定。在 (4) 中以取整值代替 \(h\) 的误差，随 \(a\downarrow0\) 在所有 \(E\) 上趋零，因为对于这个固定 \(n\)，\(uK_n'(u)\) 有界，\(h\ge h_0>0\)。有限个原分离矩的二项式和在固定 \(P\) 有极限，亦可在 \(h\) 上积分。[有限场词与实际物理平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L59-L67)

取 \(n(P)\to\infty\)，满足 (3) 的周长条件并给取整留出余量。例如可用 \(\lfloor P/(10h_1)\rfloor\)。记 \(\mu_{F,r}\) 为同一词在原混合真空中、含参考空隙 \(r\) 的定向反射谱。由 (2)–(5)，
\[
 \boxed{\quad
 \lim_{P\to\infty}\lim_{a\downarrow0}\frac{16^{n(P)}}{c_{n(P)}}A_{a,P}
       =\int_{(0,\infty)}w(\log2/E)\,d\mu_{F,r}(E).\quad}           \tag{7}
\]
为核对极限顺序，令 \(W(E)=w(u_*/E)\)。由 (3)–(5)，归一扫描量和 \(\int W\,d\mu_+\) 的差的绝对值，在固定 \(P\) 取内层上极限后至多为
\[
 U_F\left[O_w(n^{-1/2})+
  c_n^{-1}(16/27)^{2n}\int w(h)\,dh/h\right].                     \tag{8}
\]
剩下的 \(W\) 是固定的连续正能紧窗。在参考间隙 \(r\) 把正负热跃迁写成一个**带能差符号的自变量、质量非负**的测度。把间隙向前后各挪 \(s<r\)，两处未差分配对给其双侧指数尾界。原有的格距、体积收敛识别 \((-s,s)\) 上的双边 Laplace 变换，由唯一性得到该测度在每个固定连续紧窗上的收敛。其在正半轴的限制就是 \(\mu_+\)，故 (8) 给 (7)。整个推导没有把移动时距相关的收敛速度列为条件。[固定正时距热能差的传递](local_word_midpoint.md) · [实时间物理谱与 OS 热核的识别](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L91-L105)

式 (7) 无条件给 \(\lim_{a\downarrow0}A_{a,P}=O_F(16^{-n}/\sqrt n)\)；若右端正，该量级有严格正的渐近系数。即便只在沿原体积提取的一个子列对固定词证得 \(o_F(16^{-n}/\sqrt n)\)，也已证明这个词的窗权为零。因 (7) 的极限存在，各词可用各自的子列和误差常数。

## 一个有限正能窗与全部低能谱

取固定正时空盒中的可数稠密局域词。所有词用同一带起点，向正时间统一平移 \(r/2\) 后得到 \(\mu_{F,r}\) 的读出向量。假定上面的小 \(o\) 对这些词在同一 \((h_0,h_1)\) 上成立。\(W\) 在 \(I\) 内为正，(7) 先给原混合真空的逐词空窗。对连续紧窗，逐相谱读数随相连续，这是对固定正时距 Gram 作函数演算逼近的结果。相测度满支撑及非负性将零值传到指定相。正时间平移后各词仍张成稠密子空间，随即给 \(\mathbf1_I(H)=0\)。[逐相稠密的固定物理词](local_word_density.md) · [相连续性和满支撑的传递](phase_support.md)

指定相的联合能动量谱支撑在闭前向光锥，并在正时向 Lorentz 群下不变。若在 \(0<E<\log2/h_0\) 有谱，存在能量位于该开区间的非零联合谱支撑点 \(p\)。若其能量低于或等于 \(I\) 的下端，沿垂直于 \(\mathbf p\) 的空间方向作 boost，能量从 \(p^0\) 连续增加至无穷，必在某个有限快度进入 \(I\)。联合谱支撑点的每个开邻域有非零谱投影，与 \(\mathbf1_I(H)=0\) 冲突。因此 \(\mathbf1_{(0,\log2/h_0)}(H)=0\)。此步骤使用连续极限中的协变性，有限 Wilson 格上只检验同一个远离零点的正能差窗。[原 Lorentz 变换对谱测度的推送](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Spectrum.lean#L24-L48)

同一构造回答了能量截断与稠密性的区别。对任何 \(\sigma>0\)，\(e^{-\sigma H}\) 单射、自伴且像稠密。把固定稠密词统一向正时间平移 \(\sigma\)，其张成仍稠密，且 \(\|H^j e^{-\sigma H}v\|\le[j/(e\sigma)]^j\|v\|\)（\(j\ge1\)）。给定单个有限窗，\(W_n(H)\) 是范数至多 1 的算子，以 (5) 的算子范数误差逼近 \(W(H)\)。\(W(H)e^{-\sigma H}\) 作用于稠密词的闭线性张成恰为 \(\mathbf1_I(H)\mathcal H\)，因其零空间为 \(\mathbf1_{I^c}(H)\mathcal H\)。这给出有界能量向量的原词近似。用一列覆盖 \((0,\infty)\) 的窗可生成全体正能态。单个有限窗只需要检测自己的谱投影，Lorentz 协变性另外给出上述质量推论。正时间平滑本身对任意小的正能量几乎保持原振幅。[原场词上的正时间平移](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Dynamics.lean#L51-L65)

## 用十月构造的物理应力迹校准高能窗

取同一物理应力张量迹 \(\Theta\)，在单一欧氏时刻以非零 \(f\in C_c^\infty(\mathbb R^3)\) 作空间涂抹，包括原标签的有限格步时间支架。记未加正时间缓冲的能量谱为 \(\nu_{\Theta,f}\)。原迹的短距首项与正谱 Tauber 推导给原混合表
\[
  \nu_{\Theta,f}([0,E])\sim
       \frac{g\|f\|_2^2}{320\pi^2}\frac{E^5}{\log^2 E},
       \qquad g=\dim SU(2)=3 .
\]
对任意固定的 \(\rho>0\)，取 \(w_\Lambda(h)=w(\Lambda h)\)、\(r=\rho/\Lambda\)，在每个固定 \(\Lambda\) 先完成 (7) 的两个原极限。设它们给出的归一扫描量为 \(S_\Lambda\)。于是
\[
 \lim_{\Lambda\to\infty}\frac{\log^2\Lambda}{\Lambda^5} S_\Lambda
  =\frac{g\|f\|_2^2}{64\pi^2}
       \int_0^\infty y^4 e^{-\rho y} w(u_*/y)\,dy>0 .             \tag{9}
\]
确切地，\(\mu_{\Theta,f,r}(dE)=e^{-rE}\nu_{\Theta,f}(dE)\)，这个关系由固定正时距的空间 Riemann 和及真实反射配对得到。将 \(E=\Lambda y\) 代入累积谱的渐近式，缩放测度在每一个正紧区间上弱收敛至 \(g\|f\|_2^2 y^4\,dy/(64\pi^2)\)，测试 \(e^{-\rho y}w(u_*/y)\) 即得 (9)。因此每个充分高的这类固定物理窗口，在真实 \(SU(2)\) 迹上都具有严格正的 \(16^{-n}/\sqrt n\) 渐近系数。检验低能窗所需的小 \(o\) 必须来自额外的红外动力学。[真实迹的三维涂抹、两次原极限及高能累积谱](physical_field_buffer.md) · [原选定应力迹与短距首项](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/TraceBridge.lean#L24-L40)

例如在 \(1/2<h<2\) 取 \(w(h)=\cos^2(\pi\log h/(2\log2))\)，其余取零，取 \(\rho=6\)。令 \(C_{\Theta,f}(r)\) 为同一空间涂抹迹的未滤波正时距两点，则
\[
  \lim_{\Lambda\to\infty} S_\Lambda/C_{\Theta,f}(6/\Lambda)
   =\frac{6^5}{24}\int_0^\infty y^4e^{-6y}w(u_*/y)\,dy
   =0.50496646\ldots .
\]
分母的系数由 \(\int_0^\infty y^4e^{-\rho y}dy=24/\rho^5\) 或同一迹的正时距短距首项给出。这是十月物理迹在紫外极限的加权谱份额。

## 直接测量的精度与无质量对照

若从未差分的定向两点 \(C\) 开始，(1) 的精确展开为 \(\sum_{j=0}^{2n}(-1)^j {2n\choose j} C(r+(2n+j)h)\)，其中 \(C\) 始终使用原来宽 \(b\) 的带。故它也等于 \(4^n\mathbb E[(-1)^J C(r+(2n+J)h)]\)，\(J\sim\operatorname{Bin}(2n,1/2)\)。若各两点只知有同样大小的绝对误差 \(\epsilon\)，(7) 左边的最坏误差上界为 \(64^n\epsilon\int w(h)dh/h\,/c_n\)。相关采样可直接估 (1) 的端片条件均值平方，是否提供足够精度要由其联合误差支持。已证的 \(16^{-n}/\sqrt n\) 衰减来自谱乘子，可以出现在无质量理论中。

例如四维无质量自由标量点场的正时距谱为 \(d\mu_r(E)=E e^{-rE}dE/(4\pi^2)\)。这是空间动量积分 \(d^3p/[2(2\pi)^3|\mathbf p|]\) 的径向推送，对每个 \(r>0\) 有限。对任何上述 \(w\)，(7) 右侧严格为正，因而恰达已证量级。校验程序还逐项检查非对称带的有限圆热迹、反向界、格点二项式恒等式以及 \(c_n\) 的系数。运行 `python3 -B scalar/os_smoothed_word_bounds.py`。[复算程序](os_smoothed_word_bounds.py)
