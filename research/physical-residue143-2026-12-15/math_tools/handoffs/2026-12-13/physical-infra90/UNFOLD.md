# 把真实矩形的高层条件配分送回原方盒

采用 [SCREEN](SCREEN.md) 的两个时间窗和 \(Q=t^k\times R^{4-k},\,k\le3\) 的记号。写 \(H_0=R d_m,\ n=t d_m\)，\(Q_m=n^k\times H_0^{4-k}\)。\(H(\cdot)\) 表示微分熵。热力学余项先在固定 \(m,N,h,t\) 下令原 \(R=R_p\to\infty\)。记 \(Z^{\rm W}\) 为未经真空扣除的 Wilson 积分，\(Z^{\rm loc}\) 为 [SEW §1](SEW.md) 的原第 \(m\) 层截短正局部作用积分。下面用 \(\varepsilon_x\) 表示每个粗格上的误差，有
\[
              \varepsilon_x\le x^{-1/2+o(1)}+e^{-M^{1/5}},
                   \qquad n^4\varepsilon_x=o(1).
\]
此处 \(x=x_m,\ M=\exp[(\log\log x)^2]\) 取 [SEW](SEW.md) 的含义。

## 1　条件配分

记原 \(R^4\) 与短盒 \(Q\) 各自的全层联合正权为
\(e^{L_{\rm long}(C,Y)}\)、\(e^{L_Q(C,Y)}\)。
底层为 \(C=X_m\)，上层均用 [RECTANGLE §2](../../2026-12-12/physical-axis84/RECTANGLE.md) 的完整胞坐标 \(Y\)。参考测度为底层边的概率 Haar 与上层每胞概率 Haar 和均匀种子的乘积。各层树规的测度变换由树上逐边规变和 Fubini 给出。每个 \(L\) 是顶层 Wilson 对数权和各层单边输出噪声的对数和，标签由种子确定，含每一步的归一常数。每项的读取跨相邻两层，半径至多 \(O((J_j+1)/d_{j-1})\) 加三邻胞，远小于 \(r_j/100\)，固定 \(N,h,m\) 后每项有不依赖 \(R\) 的绝对上端。两个盒用相同的各层温度，局部项在根对齐平移下相同。在短盒逐层积去粗场及种子就是 \(Z_Q^{\rm W}\)。

令 \(W_Q(C)=\int e^{L_Q(C,Y)}dY\)，长盒同理。以 \(\tau\) 表示 \(C\) 在短盒上的真实概率律。条件熵恒等式给
\[
 \int\log W_Q(C)\,d\tau
       =E\,L_Q(C,Y)+H(Y\mid C),\qquad
 \log Z_Q^{\rm W}=\int\log W_Q\,d\tau+H(\tau).                    \tag{U1'}
\]
按十月的精确推前，原盒有 \(W_{\rm long}(C)=e^{v_m H_0^4-\mathcal A_m(C)}\mathcal G_m(C)\)，所以每个固定 \(C\) 都有
\[
       \log W_{\rm long}(C)
           \le H_0^4(v_m+\varepsilon_x)-A_{\rm long}^{\rm loc}(C).
                                                                    \tag{U2'}
\]
这里是密度函数的逐点式。将输入按固定所有粗根的规变换到树坐标，只在积分中替换一步核的标签实现，给定末层输出值的该核公式仍逐点相等。\(v_m\) 保留 \(N,p\) 依赖，固定 \(N,m,h\) 时有一致绝对界。例如取平坦 \(C\)，无旗，原联合权由上述局部有界性给出上下指数界，故每站点的平坦值及剥离的常数都有界。

## 2　延拓并只为高层支付条件熵

令 \(q_i=\lfloor R/t\rfloor-2\) 为每根延拓轴的整周期数，\(D=\prod_{i=1}^k q_i\)，原 \(R\) 充分大。给定 \(C\)，把它按各短轴逐格周期重复至长盒的主要区域，外侧留宽 \(O(t)\) 的接缝。各轴把起始壁放在距接缝外端至少 \(t/2\) 处，所有复制在 \(1/d_m\) 格对齐。延拓区连同各侧 \(t/4\) 的余量使用同样的重复值，其余位置可任取，称此底层为 \(C^*\)。

上层按 [SCREEN §3–4](SCREEN.md) 顺序延拓，每一步只延拓已存在的开条资料，最后一次把所有未指定的外部接缝按独立参考测度补齐。写其条件律为 \(\sigma_C\)。有
\[
 \begin{split}
 E\,H(\sigma_C)&\ge D[H(Y\mid C)-C_2\mathcal E]-O_{N,h,t}(R^3),\\
 E\int L_{\rm long}(C^*,Y')d\sigma_C(Y')
                 &=D E L_Q(C,Y)+O_{N,h,t}(R^3).
 \end{split}                                                       \tag{U3'}
\]
期望包括对 \(\tau\) 的积分。第一式逐次使用 (SC3)。第 \(i\) 次互信息费用至多 \(C_2\mathcal E\prod_{j<i}q_j\)。初始壁的微分熵即使为负，其绝对值至多 \(C_{N,h,t}R^{4-k}\prod_{j<i}q_j\)。为见此界，最初给定 \(C\) 的上层密度及一切边缘的绝对对数至多 \(C_{N,h,t}R^{4-k}\)，因为 \(L_Q\) 有同阶上端和下端。每扩一轴，条件概率是两个这样的边缘密度之比，故新上端只乘 \(C q_i\)。初壁费用再乘余下各轴的 \(q_j\)，至多 \(O_{N,h,t}(R^3)\)。

第二式只要求每项在单个半周期连同两条壁内。逐层的壁厚远大于相邻层项在本轴的读取半径，交叉加宽只增大这一余量。每个局部项从最后一次扩轴起，逐次投回一条含完整读取的半周期条，直至短盒；给定 \(C\) 的边缘逐次完全相同，以 \(C^*\) 读底层也正确。各轴中央 \(q_i t\) 区间内逐起点恰好有 \(D\) 份，外缘及接缝仅有 \(O_{N,h,t}(R^3)\) 个项。这个计数也给出
\[
                  A_{\rm long}^{\rm loc}(C^*)
                      =D A_Q^{\rm loc}(C)+O_{N,h,t}(R^3).
\]
此处截断行和 kept 读取长度远小于 \(n\)。延拓中不需让 \(C^*\) 在长盒具有绝对连续的概率律，因为下一步变分只针对给定底层的上层积分。

给定 \(C^*\)，按 Gibbs 变分原理以 \(\sigma_C\) 作试验，再用 (U3')、(U1') 得
\[
    E\log W_{\rm long}(C^*)\ge
             D\left[\int\log W_Q\,d\tau-C_2\mathcal E\right]
                         -O_{N,h,t}(R^3).
\]
和 (U2') 合并，加 \(H(\tau)\)，用
\(H(\tau)-E_\tau A_Q^{\rm loc}\le\log Z^{\rm loc}(Q_m)\)，并注意 \(D V_Q=R^4+O_t(R^3)\)。于是
\[
  {\log Z_Q^{\rm W}\over V_Q}
 \le d_m^4(v_m+\varepsilon_x)
      + {\log Z^{\rm loc}(Q_m)\over V_Q}
      + C_2{\mathcal E\over V_Q}+o_R(1).                          \tag{U4'}
\]

## 3　扣掉同一裸格的真空

对原盒按 [SEW (S7)](SEW.md) 直接有
\[
    {\log Z^{\rm W}(R^4)\over R^4}
        \ge d_m^4(v_m-\varepsilon_x)
                        +{\log Z^{\rm good}(H_0^4)\over R^4}.
\]
按 [THERMAL](THERMAL.md)，两只真实物理压强的差在先热力学、再细化限序中恰给 \(P_h(t^k,\infty^{4-k})\)。因此
\[
 \begin{split}
 G_h^{(k)}(t)
 &\le\limsup_N\limsup_p
  \left\{ n^4\left[
        {\log Z^{\rm loc}(Q_m)\over n^k H_0^{4-k}}
         -{\log Z^{\rm good}(H_0^4)\over H_0^4}
         +2\varepsilon_x\right]
         + C_2 {t^4\mathcal E\over V_Q}\right\}.                 \tag{U5'}
 \end{split}
\]
读数从始至终用同一 \(N,p,h\)。尽管 \(v_m\) 本身沿细化可能发散，它已在取细化极限前消去。这里没有给三轴下端。
