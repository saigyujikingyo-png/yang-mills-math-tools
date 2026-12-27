# 将有限压缩矩阵升回原片 Hilbert 空间

[COMPRESSION](COMPRESSION.md) 直接给热迹区间。若还需控制全部低能向量，
应让有限一步与原片算子有共同的 Hilbert 空间。本页给这样的选法。
在固定物理形状 \(s\asymp n\)，写
\[
             T=\mathcal L/\lambda,\qquad
             H_{\rm lat}=-\log T,\qquad
             K_s=\operatorname{Tr} T^s .
\]
零特征值的能量读作 \(+\infty\)。以下 \(E\) 是格步能量，
物理能量 \(E_{\rm ph}\) 对应 \(E=E_{\rm ph}/d_N\)。

## 1　逐点误差到算子误差

在 [CUBATURE](CUBATURE.md) 的开头改取
\[
 \psi(g)=e^{-\beta}\sum_{j=0}^{d}
             \frac{[(\beta/2)(1+p(g))]^j}{j!},\qquad \phi=\psi^2 .
\]
把 \(d+1\) 的第二下限提高至 \(3+\log_2(1/\tau)\)。
仍有 \(e^{-\tau}e^{\beta(p-1)}\le\phi\le e^{\beta(p-1)}\)。
求积要求加倍为 \(12d\) 阶精确，构造中计算矩至 \(24d\) 阶。
维数和工作量对数的阶不变。

在未投影片空间 \(\mathcal H=L^2(G^{3n^3},dg)\) 上，
星号一步连续核两端的**每根**空间链只入四个半磁权、一个电权，
次数至多 \(4d+2d=6d\)。每根时间链次数至多 \(12d\)。
对每根空间链的 \(6d\) 阶多项式空间作带权求值
\(f\mapsto(\sqrt{w_g}f(g))_g\)，是等距嵌入。先按正交投影延拓到整空间，
各根取张量积记为 \(J\)。星号传递在这组多项式空间以外为零，故
节点矩阵 \(T_*\) 与连续传递满足
\[
       T_*=J\mathcal L_* J^*,\qquad
       \mathcal L_*^s=J^* T_*^s J .                                \tag{W1}
\]
这里 \(T_*\) 是 [CUBATURE (C3)](CUBATURE.md) 中**未**除首值的节点矩阵。
(W1) 由逐根时间键精确求积和片空间等距性给出。

置 \(\gamma=6W\tau\)。逐点有
\(0\le\mathcal L^s-\mathcal L_*^s\le (1-e^{-\gamma})\mathcal L^s\)，
指核函数。任意两单位向量先逐点取绝对值，再用正核和算子范数，
得到 \(\|\mathcal L^s-\mathcal L_*^s\|_{\rm op}\le(1-e^{-\gamma})\lambda^s\)。
同样有 \(e^{-\gamma}\lambda^s\le\lambda_*^s\le\lambda^s\)。因此
\[
          \|T^s-\mathcal L_*^s/\lambda_*^s\|_{\rm op}
                  \le 2(1-e^{-\gamma}).                          \tag{W2}
\]
没有把逐点核序误用为 Loewner 序。

## 2　全部奇异值和统一的低窗逼近

把 (P9) 的顶盒开口矩阵还原到外面基，称 \(L_{\rm exp}\)。
将时间两端的物理节点片空间分别按重复边的等值拷贝等距嵌入，
记为 \(C_+,C_-\)，故
\[
    \big\| L_{\rm exp}
      - C_+(e^{-p_{\rm ref}W}T_*^s) C_-^*\big\|_{\rm op}\le e .
\]
设 \(l'=\|L_{\rm exp}\|_{\rm op}>e\)，用 (W1)、(W2) 和两次归一三角不等式，
得
\[
 \left\| T^s-Y\right\|_{\rm op}
        \le \delta:=2(1-e^{-\gamma})+2e/(l'-e),\qquad
 Y=J^* C_+^* (L_{\rm exp}/l') C_- J.                               \tag{W3}
\]
在 \(e,\exp\) 可能混同处，单写 \(e\) 表 (P9) 的绝对误差。
若算子范数只用外包区间，归一可以选任一合格上端并加其相对宽度。
按谱降序、含所有重数及零尾，
\[
 \left|e^{-s E_j}-\sigma_j(L')/l'\right|\le\delta,\qquad
 \|(I-\Pi)\mathbf1_{[0,E]}(H_{\rm lat})\|_{\rm op}
                              \le\delta\, e^{sE}.                 \tag{W4}
\]
第一项直接在扩大空间上作奇异值极小极大比较，嵌入的真星号矩阵与
\(L_{\rm exp}\) 比，非零谱再由 (W1) 和 (W2) 回到原片。
\(L'\) 是尚未展开等距列的小矩阵。不能假定 \(J^* C_+^*\)
对任意近似输出仍是等距。第二式中 \(\Pi\) 为任意包含 \({\rm ran}(Y)\)
的闭子空间投影，先用 \(\|(I-\Pi)T^s\|\le\delta\)，再在低窗乘逆。
方向统一，允许窗内任意叠加，不要求有限格能级分离。

令 \(q=e^{-sE}>\delta\)，则
\[
 \#\{\sigma_j(L')/l'\ge q+\delta\}
        \le N(E)\le\#\{\sigma_j(L')/l'\ge q-\delta\}.               \tag{W5}
\]
重复的首值也逐个计入。以 \(0<\delta_0<1/2\) 为要求的算子误差，
局部截断和验收按固定倍数缩小即可使 \(\delta\le\delta_0\)。
在 [COMPRESSION (P2)](COMPRESSION.md) 的条件下，对数费用至多
\[
        C\,[ n^2\log(2+\beta+\log(sn^3/\delta_0))
                                  +\log(1/\delta_0)] .           \tag{W6}
\]
只需 (P1) 时仍保留原压力项。

## 3　回传时需要哪些量

在 [ROOF 第 7 节](../../2026-12-13/physical-spectral92/ROOF.md)
的完整前提下，设同一物理形状上时间 \(s_{\rm ph}\)，空间边长 \(T_{\rm ph}\)，
普通全迹已有上端 \(K_0\)。对固定 \(E_{\rm ph}>0\)，取
\[
           M=\frac{T_{\rm ph}E_{\rm ph}}
                       {s_{\rm ph}E_{\rm ph}+\log K_0+1}.
\]
在同一相容表、同一裸提取上，若 \(M\) 足够大且有限，
在略大的物理能窗上由 (W5) 得到统一计数上端 \(M^\rho-1\)，
\(1.79\le\rho<3\pi/{\rm B}(1/2,1/4)\)，则可用该页的计数传递。
留出略大的窗或严格阈值裕量，是为防止极限特征值从窗外贴到闭端点。
同理 [COMPRESSION (P3)](COMPRESSION.md) 的真实上端若在同表达到
\(\rho\log(T_{\rm ph}/s_{\rm ph})\)，可直接走 (R1)。
任一方式都须按原格先固定物理形状，再在同一指定提取上细化，
遵守原索引与支撑相接口。一个有限格或另一份时钟的相均不能代替。

本页给了可核查的算子逼近与充分条件。没有取得上述实际冷端数据。
