# 两根峰头允许宏观协方差和整圈波动

这里只反查**一只空间的时间半群**。模型没有四维换轴、Wilson 同史、共同减法、层间相容或指定相输入。

取 \(m\to\infty,\ N=2^{\lceil e^{6m}\rceil}\)，两组大小 \(M_1=\lfloor\sqrt N\rfloor,\ M_2=N-M_1\)。令 \(V\) 的列为组指示除以 \(\sqrt{M_j}\)，\(R_\varphi\) 为实旋转，\(0<\varphi<\pi/2\)。取固定 \(\nu>0\)，
\[
 T=m\log N,\qquad z=1+e^{-\nu},\qquad b=(\log N-\log z)/T,\qquad
 D(t)=R_\varphi\operatorname{diag}(1,e^{-\nu t/T})R_\varphi^*,
\]
\[
 U_t=e^{-bt}(I-VV^*)+V D(t)V^*.
\]
这是自伴正定、正时间逐元严格正的半群。跨组元为 \(D_{12}(t)/\sqrt{M_1M_2}>0\)，同组非对角元为 \((D_{jj}(t)-e^{-bt})/M_j>0\)。\(K(t)=1+e^{-\nu t/T}+(N-2)e^{-bt}\)。原校准给
\(c=b+O(b/N)\)，\(X=N+O(1)\)，\(T=mL+O(m/N)\)，
\(F(T)=e^{(c-b)T}(2N-2)=2X+O(L)\)。
特别 \(cT=L-\log z+o(1)\)。两峰头质量比例为 \(\omega=(1,e^{-\nu})/z\)。

相邻两端同为 \(i\) 才报 \(i\)，其余报星。取固定二幂细网。\(g_i\) 为坐标向量，\(Q_i\) 秩一，\(\alpha_i\le Cb/\sqrt{M_j}\) 在组 \(j\) 上成立，故所有状态满足 SR4 的小误差门槛。令 \(\eta_j=\sum_p\omega_p R_\varphi(j,p)^2\)，则 \(p_i=\eta_j/M_j\)，\(\theta=1\)，\(\ell_i/L\to m_j\)，\((m_1,m_2)=(1/2,1)\)。组 \(j\) 的单步对角元
\(d_j=e^{-ba}+(D_{jj}(a)-e^{-ba})/M_j\)。
非空未归一质量 \(\sum_j M_j d_j^{T/a}=z+o(1)\)，空号同样为 \(z+o(1)\)。

**可见读数。** 空号时固定八弧同态概率趋一。两端均为状态 \(i\) 时，短距密度为
\[
 \log\left(\frac{K(T)\,U_{8a}(i,i)U_{T-8a}(i,i)}{U_T(i,i)^2}\right)
             =\log M_j+O(1).
\]
对径不同态时，由 \(D(T/2)\) 元素均有固定正下端，信息密度为 \(O(1)\)。空号支对径同态未归一质量
\(\sum_j M_j(U_{T/2}(i_j,i_j)^2-d_j^{T/a})=o(1)\)，\(i_j\) 是组内任一状态。非空支以 \(1-o(1)\) 概率在第二组，两种密度均为 \(L+O(1)\)。这直接核实 [TP11](Trace.md) 的短距换算。

取 \(f(x)=x\)，[TP12](Head.md) 的 \(M_f\) 趋于
\(R_\varphi^*\operatorname{diag}(1/2,1)R_\varphi\)。对 \(0<\alpha<1/2\)，
\[
 C_{ff}(\alpha T)-C_{ff}(T/2)
   \longrightarrow \frac{\sin^2\varphi\cos^2\varphi}{4z}
       \big(e^{-\nu\alpha}+e^{-\nu(1-\alpha)}-2e^{-\nu/2}\big)>0.
\]
对径协方差亦有正下端，所以位差平均给空号支整圈平均方差正下端。时间正性、驻留总权一和主峰量级仍允许 PI12 中的起段整字有波动。

## 有限代入

[脚本](head.py) 取 \(N=2^h,\ h=32,64,128,256,512\)，\(m=\sqrt h,\ n=64h,\ a=T/n\)，固定 \(\nu=3,\varphi=0.63\)。该数值菜单未满足理论构造的 \(L\ge e^{5m}\)，只检验同一有限代数。不分配 \(N\) 阶矩阵。给第 \(j\) 次试验的组号 \(s_j\)、步数 \(l_j\)、后隙 \(r_j\)（此段按步数），未筛选命中组迹精确为
\[
 \left(\prod_j d_{s_j}^{l_j}\right)
 \left(\prod_j D_{s_j,s_{j+1}}(a r_j)
       +\mathbf1_{\text{组号全同}}(M_{s_1}-1)e^{-ba\sum r_j}\right).
\]
由两维组常数空间及各自正交补分解即得。扣除组号全同时的 \(M_{s_1}d_{s_1}^n\)，再除空号质量。脚本检查三段压缩和双段能差曲线。记录中的 compress_L1 保留最长隙改变的费用，after_shift 扣去这项，macro_cov_err 比较第 \(1/4\) 至 \(1/2\) 周上的五个离散点与峰头公式。浮点差只作数值对照。
