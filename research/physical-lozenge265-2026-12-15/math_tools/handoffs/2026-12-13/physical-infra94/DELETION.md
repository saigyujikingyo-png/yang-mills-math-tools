# 任意面集的整次删面、单层正谱与总面读数

本页在**同一裸参数、同一原格**。轴长可奇可偶，取各轴至少三步。
记 \(w_\beta(g)=e^{-\beta s(g)}/z_\beta\)，
\(\widehat Z_T(\beta)=Z_T(\beta)z_\beta^{-6V}\)。
\(r_\pi,\bar s_\beta,\lambda_\pi\) 如 [FOURIER](FOURIER.md)。

## 1　全方向的归一比较

每张面给一个连续非负类函数 \(f_p\)。若各不可约型的卷积特征值满足
\[
                         |\widehat f_p(\pi)|\le r_\pi(\beta),              \tag{1}
\]
则
\[
                       \int\prod_p f_p(U_p)\,dU\le\widehat Z_T(\beta).     \tag{2}
\]
此处 \(\beta>0\) 任意。可同时删面、加任意中心元、对非中心元作独立共轭平均，
或用任意中心概率测度与 \(w_\beta\) 卷积。取 \(f_p=1\) 即是删面。
特别地，任意指定面集 \(P\) 都有
\[
           \boxed{\ \mathbf E_\beta
               \exp\Big(\beta\sum_{p\in P}s(U_p)\Big)
                                       \le z_\beta^{-|P|}\ }.             \tag{3}
\]
这也可直接替换 [CUT (5)](CUT.md)，并解除那里有限格积分估计的偶数限制。

**证明。** 先沿一根轴作时间，长 \(N\)。空间边乘积 Haar 的 \(L^2\) 上记
\(\Pi\) 为顶点规变的平均投影，\(K\) 为每边卷积 \(w_\beta\) 的张量积，
\(M_j\) 为第 \(j\) 片上所有磁面 \(f_p\) 的相乘算子。
各卷积和 \(M_j\) 都与 \(\Pi\) 交换。逐时间边积分后，每一步的电部分
是 \(\Pi K^{1/2}D_j K^{1/2}\Pi\)，\(D_j\) 在各边型上相乘
\(\widehat f_p(\pi)/r_\pi(\beta)\)，按定向可取共轭，故 \(\|D_j\|\le1\)。
这是由时间边把下一片作顶点规变的直接换元。
\(K\) 正且为迹类，可从光滑正定核或 [FOURIER 第 1 节](FOURIER.md)
的高斯分解看出。

置 \(B_j=K^{1/2}\Pi M_j\Pi K^{1/2}\ge0\)。
由循环迹及 Schatten Hölder 不等式，
\[
   \int\prod_p f_p(U_p)\,dU
             =\operatorname{Tr}\prod_{j=1}^N (B_jD_j)
                 \le\prod_{j=1}^N(\operatorname{Tr} B_j^N)^{1/N}.          \tag{4}
\]
每个右端的迹对应一只**同周期**盒，电面全复原为 \(w_\beta\)，
磁面把第 \(j\) 片原样复制到全部片。
在各项中改用另一轴作时间，已复原的面保持原状，重复四次即证 (2)。
(3) 用 \(P\) 上的 \(1\) 和其它面上的 \(w_\beta\) 代入，乘回归一因子。
此法不需逐个假设多面角色展开的系数非负。

## 2　主强度固定时，所有较低面强度都可混用

令 \(\beta\ge\beta_*(G)\) 如 [FOURIER (1)](FOURIER.md)。
对每张面任取 \(0\le\theta_p\le\beta\)，有
\[
      \boxed{\quad \mathbf E_\beta\exp\Big(\sum_p\theta_p s(U_p)\Big)
                        \le \prod_p z_{\beta-\theta_p}/z_\beta .\quad}    \tag{5}
\]
确实 \(w_{\beta-\theta_p}\) 都满足 (1)。
右端是独立单面 Wilson 律的矩母函数。特别地每张面满足
\(\mathbf E_\beta s_p\le\bar s_\beta=D/(2\beta)+O_G(\beta^{-2})\)。
任意 \(0\le t<1\) 固定，任意面集 \(P\) 有
\[
       \mathbf E_\beta e^{t\beta\sum_{P}s_p}
                 \le [(1-t)^{-D/2}(1+O_{G,t}(\beta^{-1}))]^{|P|}.        \tag{6}
\]
这是向下改动各面强度时与**齐次**强度的比较。
未在任意非齐次背景上证明每一强度的单调性。

## 3　一张电层上的联合正律

现在所有面恢复 \(w_\beta\)。仍沿第 1 节的一根时间轴，令
\(B=K^{1/2}\Pi M\Pi K^{1/2}\)，于是 \(\widehat Z_T=\operatorname{Tr}B^N\)。
对全部空间边各指定不可约型 \(\pi_e\)，以 \(P_{\boldsymbol\pi}\)
记其 Peter–Weyl 型的张量积正交投影。取离散概率
\[
       \mathbb P_T(\boldsymbol\pi)=
           \frac{\operatorname{Tr}(P_{\boldsymbol\pi} B^N)}
                {\operatorname{Tr} B^N},\qquad
       d_\pi(\beta)=\partial_\beta\log r_\pi(\beta).                       \tag{7}
\]
这里 \(d_\pi(\beta)\) 只在本页表示导数，表示维数写作 \(\dim\pi\)。
规不变投影保持完整，顶点入射类型不能耦合到平凡表示的项为零。
对某一时间步任意一批电面 \(p_e\) 把 \(w_\beta\) 换成 \(w_{t_e}\)，
其归一配分与 \(\widehat Z_T\) 的比恰为
\[
                 \mathbf E_{\mathbb P_T}
                        \prod_e r_{\pi_e}(t_e)/r_{\pi_e}(\beta).           \tag{8}
\]
其余面不变。即使 \(t_e>\beta\)，也可直接按正卷积的型展开取迹，
逐型单调求和。等价地令
\(A=\Pi M\Pi K^{1/2} B^{N-2} K^{1/2}\Pi M\Pi\ge0\)，则
\(B^N=K^{1/2}A K^{1/2}\)。换该步电核就是以新卷积对 \(A\) 取迹。

取所有 \(t_e=0\) 时，删去这张电层上一批面与原归一配分的比，
正是对应边型**全部平凡**的概率。各 \(t_e\) 在 \(\beta\) 处各微分一次则得，
对同一时间步任意不重复的电面集 \(P\)，
\[
   \mathbf E_\beta\prod_{p_e\in P}(\bar s_\beta-s(U_{p_e}))
            =\mathbf E_{\mathbb P_T}\prod_{p_e\in P}d_{\pi_e}(\beta)
            \ge0\qquad(\beta\ge\beta_*).                                  \tag{9}
\]
逐型微分可用光滑核在紧 \(\beta\) 区间的迹范数收敛。也可用
\(e^{-\beta}\sum_{j\ge0}\beta^j(\Re\operatorname{Tr}/d)^j/j!\) 的正卷积展开，
每个幂的迹范数为一，微分后绝对可和。最后一步才用 (2) 的导数正性，
见 [FOURIER](FOURIER.md)。

这个正律有一致尾界。对同一层任意空间边集 \(E\)，在 \(\beta\ge\beta_*\) 上
\[
 \mathbf E_{\mathbb P_T}\exp\left\{c\sum_{e\in E}
    \left[\beta d_{\pi_e}(\beta)+
                  \min(\lambda_{\pi_e}/\beta,\sqrt{\lambda_{\pi_e}})\right]\right\}
                                        \le C^{|E|}.                       \tag{10}
\]
为证它，在 (8) 用 \(t_e=2\beta\)，左边配分比至多
\((z_\beta/z_{2\beta})^{|E|}\le C^{|E|}\)，因为未归一面权逐点减小。
由 [FOURIER (4)](FOURIER.md) 的高斯表示，改变方差并用 Jensen，
\[
 \log \frac{a_\pi(2\beta)}{a_\pi(\beta)}
           \ge-\tfrac m2\log2+\frac{u}{4\beta}
           \ge \tfrac\beta2 d_\pi(\beta)-C .
\]
这里 \(m\) 是矩阵实坐标数，\(\beta\bar s_\beta=O(1)\)。
对 \(r_\pi\) 的比下端只会增大。
再由 [FOURIER (2)](FOURIER.md) 的逐型下端即得 (10)。
以上各式都用原 Gauss 热迹而非去投影的时间规迹。

## 4　同一十盒上的总面表达式

沿每根轴 \(\mu\) 作一次 (7)，得 \(\mathbb P_{T,\mu}\)。
每个面从两个方向各计一次，时间平移后各层相同。故
\[
   6V\bar s_\beta-\mathbf E_\beta S
       =\frac12\sum_{\mu=1}^4 n_\mu
           \mathbf E_{\mathbb P_{T,\mu}}
                   \sum_{e\ {\rm spatial\ to}\ \mu}d_{\pi_e}(\beta).
\]
尤其 [第 93 轮 RAW](../physical-cold93/RAW.md) 的 \(t_n\) 精确等于
\[
      \boxed{\quad
       \frac1{2592}\sum_T m_T\sum_\mu n_\mu
           \mathbf E_{\mathbb P_{T,\mu}}\sum_e d_{\pi_e}(\beta).\quad}       \tag{11}
\]
公共单面项完全消去。沿每个固定原表示的相同历史，充分细格上被加权的
四轴读数逐一非负，且 (10) 控制逐层的高型尾。
**带符号的十盒组合仍待估计。** (9) 的中心是独立单面均值，
并非热盒本身的均值。(11) 不能只凭正性就比较不同盒的和。
[固定斜率变号](PROFILE.md) 和 [连通变号](CONNECTED.md)
分别说明省略完整表示依赖和提前使用渐近定号的风险。
