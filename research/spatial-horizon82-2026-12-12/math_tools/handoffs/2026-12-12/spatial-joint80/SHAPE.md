# 同步扭转的形状和第一项格修正

记 \(L_i=m a_i\)，\(A=\prod_i a_i\)，\(a_i>0\)，格长取整数。下面的 \(m\) 是空间参照长度，局部替换 [JUMPS](JUMPS.md) 的有限中心标号数。对 \(k\in\mathbb Z^3\setminus\{0\}\) 记
\(v=a k=(a_i k_i)_i\)，\(D(v)=\sum_i v_i^4/|v|^4\)，
\(\theta_\alpha=(\alpha(x_i))_i\)。在 [JOINT (G1)](JOINT.md) 的同一三根绕圈上定义
\[
 \begin{split}
  W_0(x)&=\frac{A}{\pi^2}\sum_{\alpha,k}
                 \frac{1-\cos(k\cdot\theta_\alpha)}{|v|^4},\\
  W_2(x)&=\frac{4A}{\pi^2}\sum_{\alpha,k}
                 \frac{(2D(v)-1)(1-\cos(k\cdot\theta_\alpha))}{|v|^6},\\
  |dx|_a^2&=A\sum_i |dx_i|^2/a_i^2,\qquad
           ds_0=\sqrt{2W_0}\,|dx|_a .
 \end{split}                                                       \tag{G23}
\]
各 \(k\) 求和都排除零。记 \(S_0(\eta)\) 为从单位到 \(\eta\) 的最小 \(ds_0\) 长度，\({\cal M}_\eta\) 为取到最小的路族。对应格长 \(L_i\) 的 (G1) 记成 \(S_L\)。有

* 不限长宽比，\(\min L_i\to\infty\) 时，
\(S_L=(1+O((\min L_i)^{-2})) S_0\)。每次按自身的实际 \(a_i\) 计算 \(S_0\)。
* 对正紧形状集和任一非单位标号，
\(S_L-S_0\asymp m^{-2}\)。固定实际形状，沿保持该形状的整数格子，
\[
      \lim m^2(S_L(\eta)-S_0(\eta))=
         \min_{\gamma\in{\cal M}_\eta}
                   \int_\gamma\frac{W_2}{2W_0}\,ds_0>0 .            \tag{G24}
\]
在零点把被积的比值延为零。并列极小路按整个路族取小，不要求个别几何支在改变形状时可微。

当 \(m\to\infty\)，\(L=h^{-o(1)}\)，(G13) 的误差为 \(o(m^{-2})\)。所以同一 (G24) 也成立于 \(-h\log r_\eta\) 替换 \(S_L\)。给定绝对形状的中心跳率有共同的格修正方向。

## 1　离散傅里叶系数

采用 \((2\pi)^{-3}\) 的傅里叶归一。对 \(\Omega(p)\) 在零点展开，\(r=|p|\)，有
\[
 \Omega=r-\frac{r^4+\sum_i p_i^4}{24r}+O(r^5),
 \qquad
 -\widehat\Omega(v)=
      \frac{1}{\pi^2|v|^4}+\frac{4(2D(v)-1)}{\pi^2|v|^6}
                              +O(|v|^{-8}).                          \tag{G25}
\]
第二式取非零整数 \(v\)。证明可在原点附近插入一份光滑截断。第一式余项在半径 \(\delta\) 的二进环上第 \(j\) 阶导数至多 \(C_j\delta^{5-j}\)，由解析极坐标展开。分部积分 \(N>8\) 次后，各环对系数贡献至多 \(C_N\delta^8(1+\delta|v|)^{-N}\)，求和即得余项。被截断的齐次项与其整个欧氏空间变换在非零大频率上只差任意次衰减量，可在半径大于定值的环上用同样的分部积分。欧氏 \(\widehat{1/r}=1/(2\pi^2|v|^2)\) 由径向积分加 \(e^{-\epsilon r}\) 后取极限得。乘 \(r^2,r^4,\sum_i p_i^4\) 分别作用 \(-\Delta,\Delta^2,\sum_i\partial_i^4\)，其中
\[
 \Delta^2 |v|^{-2}=24|v|^{-6},\qquad
 \sum_i\partial_i^4|v|^{-2}=(-216+384D(v))|v|^{-6}.
\]
得 (G25)。绝对收敛后，原动量取样把各方向频率限制成 \(L_i k_i\)。于是
\[
 m W=W_0+m^{-2}W_2+R,\qquad
 |R|\le C\, A m^{-4}\sum_{\alpha,k}
                     \frac{1-\cos(k\cdot\theta_\alpha)}{|v|^8}.
                                                                    \tag{G26}
\]
用 \(m|v|\ge\min L_i\) 即得无长宽比限制的相对上端，因 \(|dx|_L=\sqrt m |dx|_a\)。

## 2　符号需要按方向求和

对 \(v=(1,1,1)\)，(G25) 的第二系数为负。尽管如此，对正紧形状集记 \(\delta=\operatorname{dist}(x,Z(G)^3)\)，则
\[
                 W_0\asymp\delta,\qquad W_2\asymp\delta^2,\qquad
                           |R|\le C m^{-4}\delta^2 .               \tag{G27}
\]
第一式从 [GEODESIC (K2)–(K4)](../small-bridge80/GEODESIC.md) 的单轴上下端和 (G26) 即得。亦可由 (G23) 对角距离分频求和给上端，再按一个轴的零横频给下端。后二式的上端直接用 \(1-\cos u\le u^2/2\) 与 \(\sum |k|^{-4}<\infty\)。

为证下端，对一根 \(\alpha\)，按顺序每次只把一个方向从零扭到指定角，保留此前方向已投入的角。第 \(i\) 项的其它两角记为 \(\vartheta_j\)（已投则 \(\theta_{\alpha,j}\)，未投则零）。令
\[
  q=(t,((2\pi b_j+\vartheta_j)/a_j)_{j\ne i}),\qquad
  \int_*=\sum_{b\in\mathbb Z^2}\int_{\mathbb R}\frac{dt}{2\pi}.
\]
在格和中，\(\int_{*,m}\) 取每个 \(q\) 坐标在 \([-\pi m,\pi m)\)。在另两角已固定时的一维行列式，按 [SHAPE (P3)](../small-coulomb76/SHAPE.md) 作对数展开并缩放，给 \(mW\) 的这部分
\[
        2\sum_{n\ge1}\frac{1-\cos(n\theta_{\alpha,i})}{n}
                           \int_{*,m}e^{-n a_i m\Omega(q/m)} .
\]
这里辅助积分 \(t\) 对应原时间的动量变量。减去 \(\int_*\) 及指数中的 \(|q|\) 版本，再乘 \(m^2\) 取极限，得
\[
   \frac{a_i}{12}\sum_{n\ge1}(1-\cos(n\theta_{\alpha,i}))
       \int_* \frac{|q|^4+\sum_j q_j^4}{|q|}
                                      e^{-n a_i |q|}.              \tag{G28}
\]
在 \(q=0\) 处取零。因格域内
\(c|q|\le m\Omega(q/m)\le |q|\)，
\(|m\Omega(q/m)-|q||\le C |q|^3/m^2\)，扩大域外的指数尾也可用 \(C n |q|^3e^{-cn|q|}\) 控制缩放后之差。积分求和收敛。故先固定有理形状取整数倍数即得 (G28) 汇总等于 \(W_2\)，再由绝对收敛和连续性推广到全部正形状。取第一谐波、每个横频的最近代表及 \(1\le t\le2\)，给 \(c(1-\cos\theta_{\alpha,i})\)。正负各根和各轴相加即为所需下端，因为伴随的核是有限中心。

## 3　先对所有路径一致展开，再取极值

由 (G27)，\(G=W_2/(2W_0)\) 延为连续非负函数，在中心以外严格正。沿任一路径，真长度为
\[
        \int (1+m^{-2}G+O(m^{-4}))\,ds_0 .
\]
任何连接不同中心的路必穿过距有限中心集至少固定距离的一段固定普通长度，该段上 \(G\) 和 \(ds_0/|dx|_a\) 都有正下端。上端取固定的有限长连接或最短路。最短路存在性与普通可求长性同 [GEODESIC §3](../small-bridge80/GEODESIC.md)，因为 (G27) 的尖点上下端相同。由此得正紧形状集的双边估计。

现固定 \(a\)。取格势最短路，按 \(ds_0\) 匀速参数化到 \([0,1]\)。其 \(ds_0\) 长度为 \(S_0+O(m^{-2})\)。在 \(ds_0\) 距离诱导的紧空间中取一致收敛子列，极限仍为匀速最短路，因为两端距离达到 Lipschitz 上端。沿子列 \(\int G\,ds_0\) 连续，故下极限至少为 (G24) 右侧，极小值由同一紧性取到。反向取该极小路作真格竞争即得。
