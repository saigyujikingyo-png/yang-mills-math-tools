# \(U(1)\) 在同一热读数中的反向对照

[分块计算](COMPRESSION.md) 和 [开盒估计](FOLD.md) 是有限张量事实。
即使在 \(U(1)\)，它们也成立。这里在真实紧 \(U(1)\) 的一维忠实表示中
直接算一列热迹，说明单性进入了哪一项。
没有对 \(U(1)\) 假设任何非阿贝尔时钟。

取 \(\beta\to\infty,\ t\to\infty,\ t\le(\log\beta)^A\)，\(A>0\) 固定。
四边 \(n_i\) 与 \(t\) 的比值在正紧集中。令 \(T=n_1,\ W=\prod_i n_i\)。
色内积使圆周长 \(2\pi\)。则
\[
 \begin{split}
 \log Z_{\mathbf n}^{\rm W}
    &=-\tfrac32(W-1)\log(2\pi\beta)
                    +\tfrac12\log W-\log\det{}'\Delta_{\mathbf n}+o(1),\\
 S(T;n_2,n_3,n_4)
    &=\tfrac32\log(2\pi\beta)
             + f_{\mathbf a}(r)\big|_{D=1}+o(1),\qquad
       r=T/t,\quad \mathbf a=(n_2,n_3,n_4)/t .                    \tag{U(1)}
 \end{split}
\]
\(f_{\mathbf a}\) 与 [UNIFORM 第 1 节](UNIFORM.md) 相同。
这里的 \(3/2\) 不能由单群的 \(D/2\) 代 \(D=1\) 得到。
非阿贝尔单群的 Lie 中心为零，四谐分量由交换子积分控制，
见 [第 91 轮 VOLUME](../../2026-12-13/physical-renorm91/VOLUME.md)。
在三色维数上还有一笔 \(\log\log\beta\)。阿贝尔群的四谐分量在整环面上自由。

## 1　真正紧群的面角

写 \(d_0,d_1,d_2\) 为实胞腔差分，\(V=\operatorname{im}_{\mathbb R}d_1\)。
边角 Haar 的面像为 \(V/(2\pi \mathcal L)\) 上的归一 Haar，
\(\mathcal L=V\cap\mathbb Z^{6W}\)。这是整数矩阵诱导的环面同态。
格上每个方向的圆分解成一个整数零胞、一个整数一胞及若干
\(0\to\mathbb Z\xrightarrow{1}\mathbb Z\to0\) 的直和。
可用删掉一条边的树差作非零对，剩余一坐标取整圈和。
四向张量积后，含可缩因子的分量仍可缩。故二次上同调无扭，
闭二形式以六个坐标环面的周期识别余类。特别
\(\mathcal L=\operatorname{im}_{\mathbb Z}d_1\)。

令 \(L_{\max}=\max_i n_i\)。按
[第 98 轮 LAW (6)](../../2026-12-13/physical-source98/LAW.md)，
真实带权律下所有主面角 \(\theta_f\in[-\pi,\pi]\) 都满足
\(|\theta_f|\le\beta^{-1/2}L_{\max}^5\) 的概率趋一，
因弦距和角距可比，异常至多 \(C W e^{-cL_{\max}^{10}}\)。
这些角的胞和、六个环面和均取值于 \(2\pi\mathbb Z\)，又都严格小于 \(2\pi\)，
故在 \(V\) 内。反之 \(V\) 此小盒内的点给唯一的主角。
\(\beta\sum_f(1-\cos\theta_f)=\beta\|\theta\|^2/2+o(1)\) 在盒内一致，
高斯在盒外的概率也趋零。以上论证甚至适用于最大边为 \(\log\beta\)
的任意固定次幂，最小边至少四。

## 2　整数余体积

对任一整数线性映射 \(A\)，核内的整数格是原格的本原子格。
补成原格整基后，垂直投影至核的正交补所得商格的余体积为核格余体积的倒数。
乘所有非零奇异值之积即得像格余体积。

记 \(\Delta=d_0^*d_0\)，撇号去一个常值方向。
常值整数格的余体积 \(\sqrt W\)，故整数梯度的余体积为
\(\sqrt{\det{}'\Delta/W}\)。
整数闭一形式除梯度后的一组基在各向的常值投影为 \(1/n_i\)，
长度之积为 \(\prod_i\sqrt W/n_i=W\)。
因此 \(\ker d_1\) 的整数格余体积为 \(\sqrt{W\det{}'\Delta}\)。
在每个非零 Fourier 频率上，旋度是频率向量的外乘，
有三个相等的非零奇异值 \(\sqrt{\Delta(p)}\)。于是
\[
           \dim V=3(W-1),\qquad
           {\rm covol}(\mathcal L)=\det{}'\Delta/\sqrt W .
\]
将第 1 节的高斯积分除以
\((2\pi)^{3(W-1)}{\rm covol}(\mathcal L)\)，得首式。

## 3　真正首根

保持三条空间边。令 \(\omega(p)=2\operatorname{arsinh}(\sqrt{\Delta_s(p)}/2)\)。
每一非零空间频率上的时间乘积为 \(e^{T\omega}(1-e^{-T\omega})^2\)，
零空间频率除去常模后的乘积为 \(T^2\)。所以在首式的适用区间内恰有
\[
 \log Z_T^{\rm W}=T C_{\rm sp}
  +\tfrac32\log(2\pi\beta)
  +\tfrac12\log(n_2n_3n_4)-\tfrac32\log T
  -2\sum_{p\ne0}\log(1-e^{-T\omega(p)})+o(1),
\]
\(C_{\rm sp}=-(3n_2n_3n_4/2)\log(2\pi\beta)-\sum_{p\ne0}\omega(p)\)。
取 \(q=\lceil(\log\beta)^2\rceil\)，用同样的首式于 \(qT,2qT\)。
由最高根及时间单调，
\[
     q^{-1}(\log Z_{2qT}^{\rm W}-\log Z_{qT}^{\rm W})
            \le T\log\lambda
            \le q^{-1}\log Z_{qT}^{\rm W}.
\]
两端与 \(T C_{\rm sp}\) 之差趋零。
对时长 \(T\) 的非零频率项，用 \(\omega(p)\ge c|p|\)
和正紧形状下的指数尾求和，得 (U(1)) 第二式。

这个对照只断言给定紫外列的热量。不能由有限格快速收缩推出阿贝尔或单群的冷隙。
