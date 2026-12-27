# 把单列预测截成有限窗

沿用 [ORIGINAL](ORIGINAL.md) 的 \(W,Y_s,Y_{s+1},m(s)\)。本页固定读数规则，给出能保证指定指数精度的一种窗宽。费用估计不要求这些窗是最小的。

## 1　单点条件熵误差由无条件块熵差支付

在 \(\mu_m\) 上，设 \(Y\) 为远侧一条或多条本层带，\(\mathcal Y\) 为其全部空间读数。取边长 \(n\) 的空间立方体 \(B\)，\(C_n=[-n,n]^3\)，\(P_0\) 为字典序前列。逐列按同一次序读 \(W_B\) 时，把每一列移回原点，已读列都在 \(P_0\cap C_n\) 里，且 \(B\) 中全部 \(Y\) 也移入 \(C_n\)。于是
\[
 \begin{split}
 0&\le h(W_0\mid W_{P_0\cap C_n},Y_{C_n})
                     -h(W_0\mid\mathcal W_-\vee\mathcal Y)\\
  &\le |B|^{-1}h(W_B\mid Y_B)-h_{\mu_m}(W\mid\mathcal Y)\\
  &\le |B|^{-1}h(W_B,Y_B)-h_{\mu_m}(W,Y).
 \end{split}                                                       \tag{T27}
\]
最后一行减掉的是 \(|B|^{-1}h(Y_B)-h_{\mu_m}(Y)\ge0\)。掩码次序的平均同样成立。特别不需要任何掩码下的逐场混合估计。

取 \(n=Ld_m-2a_m\) 如 [LOCAL](LOCAL.md)，\(L\) 为整数物理宽度。末行乘 \(d_m^3\) 后至多是 (T16) 的右端，因为微分熵 \(h(W_B,Y_B)\le0\) 且 \(d_m^3/|B|\ge L^{-3}\)。对两次预测分别应用此式，得 \(D_m^{\rm loc}(s)\) 与下式的误差上端
\[
 D_{m,n}(s)=d_m^3 I_{\mu_m}\big(W_0:(Y_s)_{C_n}
                      \mid W_{P_0\cap C_n},(Y_{s+1})_{C_n}\big).
\]
具体地，在 (T16) 用空弧 \(u=\lfloor\sqrt L\rfloor\)，读宽 \(w\le s+3\)，
\(k=\lfloor L/(w+2\epsilon_m+u)\rfloor\)。两次截断的条件熵误差均非负，故差分的绝对误差不超过二者上端的较大者。另加一条过去带后的更短空间窗见 [PINNED](PINNED.md)。

对任意固定 \(A>0\)，可取 \(L=\lceil e^{A s}\rceil\)，也可取 \(L=\lceil e^{s\log(2+s)}\rceil\)。两者都令 \(m=m(s)\) 如 (T26)，在 [T1](BLOCKS.md) 用 \(j=m+1\)。因为
\(b_{m+1}=O(\sqrt s\log(2+s))\)，有 \(d_{m+1}=e^{o(s)}\)，且 \(b_{m+1}^{100}<Ld_{m+1}\le e^{2b_{m+1}^2}\)。式 (T16) 的遗漏列常数来自 (P8)，可显取 \(C_m\le C b_m d_m^4(1+a_m)\)，也是 \(e^{o(s)}\)。所以
\[
 \boxed{\quad
     |D_{m,n}(s)-D_m^{\rm loc}(s)|
                  \le L^{-1/2} e^{o(s)} .
        \quad}                                                     \tag{T28}
\]
这里 \(L,k,j\) 都在每个给定 \(s\) 上先固定，随后作 \(N,R\) 提取，最后才取 \(s\to\infty\)。第二种 \(L\) 的误差超指数，故 (T26) 的等号和判据把 \(D_m^{\rm loc}(s)\) 换成 \(D_{m,n}(s)\) 仍然成立。第一种给
\[
 \Delta_\xi\ge
     \min\!\left\{\frac A4,\
                  \limsup_s\frac{-\log D_{m(s),n}(s)}{2s}\right\}.
\]
两种均只涉及局部极限的有限边缘。相同论证对 (T22) 的两带量也成立。

## 2　原盒上随 \(R\) 增长的时距

在本节直接保留原方体，令 \(s=\lfloor C_0\log R\rfloor\)，\(C_0>0\)，\(m=m(s)\)。取 \(0<\theta\le1\)，可取 \(L\asymp R^\theta\) 且 \(q=\lfloor R/L\rfloor\ge3\)，满足
\[
              1-qL/R\le C/L.
\]
当 \(\theta\le1/2\) 取 \(\lfloor R^\theta\rfloor\)，当 \(1/2<\theta<1\) 取 \(\lfloor R/\lfloor R^{1-\theta}\rfloor\rfloor\)，当 \(\theta=1\) 取 \(R/4\)。在 (T1) 里余区费用可逐字按 \(1-(qL/R)^4\) 计算，因该项只来自整个余区置一。令 \(n=Ld_m-2a_m\)，仍有 \(2n+1<R d_m\)。

定义 \(D^{\rm tor}_{m,n}(s)\) 为 (T28) 所用的截断条件互信息，改用真实原盒第 \(m\) 层，原点以外各空间列的前列关系按独立均匀次序数决定，并对这些数取平均。等价地，先对每个保留率 \(p\) 在 \(C_n\setminus\{0\}\) 内用独立 \(p\) 掩码，再对 \(p\in[0,1]\) 均匀积分。不是固定 \(p\) 的结论。记 \(d_{R,N}(s)=R^{-3}(I_s-I_{s+1})\)。则存在误差上端 \(\zeta_{R,N}\ge0\) 使
\[
 \boxed{\quad
 (1-\eta_m)d_{R,N}(s+1)-\zeta_{R,N}
          \le D^{\rm tor}_{m,n}(s)
          \le (1+\eta_m)d_{R,N}(s)+\zeta_{R,N},
 \quad
       \limsup_N\zeta_{R,N}\le R^{-\theta/2+o(1)} .
 \quad}                                                            \tag{T29}
\]
下标 \(m,n\) 已由 \(R\) 确定，\(N\) 取充分大。

**证明。** 未截断时，由平移和独立次序数平均，整带的条件互信息恰为一列预测乘空间列数。用 (C2) 和 (T23) 在有限盒上重做 (T25)，所得两端只多出 \(E_m\) 与至多 \(R^{-3}S(R/2)\)。因为两条远带合读仍可放入宽 \(1+\eta_m\) 的完整原弧，另一空弧长至少 \(R/2\)。凸性直接在本格上用。额外热迹按[本轮 (P6)](../physical-thermal85/PRESSURE.md) 取内层上极限为 \(O(R^{-1})\)。

对于截断误差，(T27) 的第一行按次序数取平均，把无限条件熵换成全环面的每列条件熵，第二行同理。下端由给全环面的条件更多得到，上端仍逐个平移 \(B\) 中的列。最后一行被减掉的 \(Y\) 项也非负，可在环面上按独立次序比较全环面和 \(B\) 的逐列熵。设 \(U=(W,Y)\)，则需付的物理误差至多
\[
   \frac{d_m^3}{|B|}h(U_B)-R^{-3}h(U_{\rm tor})
      \le R^{-3}\big[q^3 h(U_B)-h(U_{\rm tor})\big].
\]
右端由 [T7](MULTI.md) 在原盒上直接控制，\(q^3|B|\le (R d_m)^3\) 且 \(h(U_B)\le0\)。取 \(u=\lfloor\sqrt L\rfloor,\ j=m+1\)，有 \(l=qk\asymp R/\sqrt L\)。分盒两项除以 \(l R^3\) 后合计至多
\[
     C\sqrt L\, d_j^4 b_j^a
         \left((Ld_j)^{-1}+L^{-1}+e^{-c b_j^3}\right)
                      \le R^{-\theta/2+o(1)}.
\]
补回遗漏列需 \(O(C_m(s+4)/L)\)，而 \(R^{-3}S(u)\) 按 (P6) 取 \(\limsup_N\) 为 \(O(L^{-1/2})\)。这就证明 (T29)。此处只在固定 \(R\) 上用热迹内层上极限，没有要求任意浅加细的误差一致。

特别地，若沿原提取的无界 \(R\) 子列有
\(\liminf_N D^{\rm tor}_{m,n}(s)\le R^{-\delta+o(1)}\)，由 (T29) 和 [A34](../physical-audit84/DROP.md) 得所有支撑相
\[
                    \Delta_\xi\ge
                             \frac{\min(\delta,\theta/2)}{2C_0}.
\]
这给出仅用本层有限窗的充分条件。现有无条件上端仍只有 \(O((\log R)^{-2})\)，由 (T29)、[原片差分界](../physical-cooling85/PREDICT.md) 即得。
