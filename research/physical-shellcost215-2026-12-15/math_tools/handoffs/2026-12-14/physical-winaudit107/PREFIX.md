# 同体积矩形对数比的累计门槛

用[反查稿 §1](README.md) 的同一张普通 Wilson 表，另沿用第 106 轮 [GEO (1)–(7)](../physical-thermalflow106/GEO.md)、[PREFIX §1、§3–4](../physical-thermalflow106/PREFIX.md) 的有理正组合、有限段误差、谱多项式及整数段输入。这里不假设 \(U_n,d_n,b_n\) 有上界。只比较同一个群、同一运行、同一减法、同一物理前缀。记
\[
  D_{i,s}=\log\frac{Z_{i+1}(s;4,8,32)}{Z_i(16s;4,8,32)}
      \quad(s=1,2),\qquad P_N=\sum_{0\le i<N}D_{i,1}.
\]
由[两体积 §1–2](TWO.md)，\(D_{i,1},D_{i,2}\ge0\)，对应的是 \(32:1\) 和 \(4:1\) 两次真实斜向比较。第一项把 \((2;64,8,16)\) 与 \((4;32,8,16)\) 比较，均用第 \(i\) 层长度单位。因为四体积相同，普通配分比消去共同体积项。不得将它换成两个空间各自的真空归一迹之比。

**条件结论。** 任一行中，若 \(\liminf_{N\to\infty}P_N/\log N\) 严格小于该行门槛，则得到 [BRIDGE](../physical-roofaudit100/BRIDGE.md) 的严格有限初值，进而得到指定支撑相的共同正隙。

| 额外条件 | 门槛 \(\beta\) | \(\theta=1/(2\beta)\) |
|---|---:|---:|
| 无 | \(1868/2093\) | \(2093/3736\) |
| \(J_i\to0\) | \(3313747/3536715\) | \(3536715/6627494\) |

保留负项有更精确的版本。令
\[
 S_N=\sum_{i<N}(2D_{i,1}-D_{i,2}),\qquad
 G_N=\theta\max_{0\le r\le N}S_r,\qquad S_0=0.
\]
若没有严格初值，则
\[
             \boxed{\qquad\sum_{N\ge1}
                  \frac{e^{-G_N}}{1+G_N}<\infty .\qquad}           \tag{F1}
\]
因 \(G_N\) 非减，若在一列有 \(G_N\le\log N-\log\log N+O(1)\) 就足够验收。可用较大的 \(P_N/\beta\) 替换 \(G_N\)。实际原运行是否满足这项等面积矩形比条件仍待核验。证明允许 \(S_N\) 下降，所以这里保留历史最大值。

## 1　短圆与四个曲率的恒等式

置 \(z_i(t)=\log Z_i(t;4,8,32)\)，\(Y_i=2z_i(1)-z_i(2)=\log X_i\)。设
\[
 C_{ir}=2z_i(2^r)-3z_i(2^{r+1})+z_i(2^{r+2}),\qquad
 A_i=\sum_{r=0}^3 C_{ir},\qquad
 j_i=\sum_{r=0}^3 a_r C_{ir},\qquad
 a=(1/4,3/8,7/16,15/32).
\]
由时间凸性 \(C_{ir}\ge0\)。\(j_i\) 是 GEO 的 \(235,32\) 行，与 \(J_i\) 满足 \(j_i\le J_i\le16j_i/15\)。直接望远镜求和给
\[
 A_i=Y_i-2z_i(16)+z_i(32),\qquad
 2D_{i,1}-D_{i,2}=Y_{i+1}-Y_i+A_i .                               \tag{F2}
\]
因此 \(H_N=\sum_{i<N}j_i\le(15/32)(S_N+Y_0)\)，即使中间发生任意大的下降也成立。由 (F2)，有符号版本的 \(S_N\) 可只读同一空间的时间 \(1,2,16,32\) 并作端点消元。单步等价于第 103 轮 [PURITY (8)–(10)](../physical-rigid103/PURITY.md) 的两个逆纯度之比取对数。

## 2　一个控制四项等权和的势

记 \(V^s,V^\ell,W\) 为 GEO 中同空间的 short、long、spectrum 三个势，\(c_s=69/208,\ c_\ell=1647/4784\)，\(\lambda=1/c_\ell\)。写 \(\Delta V_i=V_{i+1}-V_i\)。该页给出
\[
 c_s\Delta V^s_i=j_i^s-B_i^s,\qquad
 c_\ell\Delta V^\ell_i=j_i-B_i^\ell,\qquad
 j_i^s=\sum_{r=0}^2 a_r C_{ir},\qquad B_i^s,B_i^\ell\ge0 .
\]
按第一行取 \(c=c_\ell,\ Q=V^\ell\)。按第二行取 \(c=1000/2591,\ Q=W\)，只从充分晚的固定层开始。令 \(B_i=j_i-c\Delta Q_i\)。两种情形 \(B_i\ge0\)。在第二种情形还有 \(B_i\ge\eta j_i\) 对某个固定 \(\eta>0\) 成立，因为[第 106 轮 PREFIX (11)](../physical-thermalflow106/PREFIX.md) 给
\[
      \Delta W_i\le(25909/10000)\Phi(j_i),\qquad
      \Phi(j)=\tfrac{15}{32}(e^{32j/15}-1),\qquad \Phi(j)/j\to1 .
\]
这里 \(25909/10000<2591/1000\)，不能把二者都先舍入成相同小数。

取
\[
 U_i^*=\frac{14c Q_i+c_s V_i^s}{14c+c_s},\qquad
 \rho=\frac{105/16}{14c+c_s},\qquad \theta=\rho/(1+\rho).
\]
十四份长时费用和一份短时费用使 \(C_{i2},C_{i3}\) 的系数相同。精确余项为
\[
 \rho A_i-\Delta U_i^*
  =\frac{14B_i+B_i^s+(45/16)C_{i0}+(15/16)C_{i1}}{14c+c_s}
          \ge0 .                                                   \tag{F3}
\]
再置 \(V_i=\theta Y_i+(1-\theta)U_i^*\)。按 (F2) 得
\[
 \tau_i=\theta(S_{i+1}-S_i)-\Delta V_i
        =(1-\theta)(\rho A_i-\Delta U_i^*)\ge0 .                   \tag{F4}
\]
设有效起点为 \(i_0\)，令 \(T_n=\sum_{i_0\le i<n}\tau_i\)。故
\[
           V_n\le C_0+G_n-T_n,\qquad
           H_n+T_n\le C(1+G_n) .                                  \tag{F5}
\]
首式只需 \(G_n\ge\theta S_n\)，第二式用 \(H_n\le(15/32)(S_n+Y_0)\)、GEO (5) 对各势及 \(Y_n\) 的粗界和 (F4) 求和。更换固定起点只改变常数。没有把 \(\Delta S_i\) 擅自换成 \(\Delta\max_{r\le i}S_r\)。

## 3　在含跳跃的有限段上求和

说明第 106 轮 PREFIX §4 的分段为何可在这里使用。对任一有限前缀按
\[
       k=\lfloor G_n\rfloor,\quad l=\lfloor T_n\rfloor,\quad
       h=\lfloor H_n\rfloor
\]
同时切段。三个序列都非减，每组三元数至多给一段 \([a,b]\)，且 \(l,h\le C(1+k)\)。引入第三项保证每段内部 \(\sum_{a\le i<b}j_i<1\)，即使 \(G_n\) 停在原地也成立。删去内部 \(j_i>.01\) 的点和末点，只分成固定多个子段。

令 \(R_i^\circ=j_i+B_i^s\)，\(e_i\) 为 GEO (7) 的误差，右端层取 \(b\)。在剩余任一段内的两点 \(p<q\)，取 \(d\le p<q\le b-d\)，有
\[
      \sum_{p\le i<q} R_i^\circ
                  \le C\left(\sum_{p\le i<q}\tau_i+e_p+e_q\right). \tag{F6}
\]
第二行门槛的情形直接由 (F3) 及 \(B_i\ge\eta j_i\) 得到。第一行门槛的情形用同一 (11) 在 \(0\le j_i\le.01\) 上的
\(\Delta W_i\le(\lambda-\eta') j_i\)，其中可取 \(\eta'=1/10\)。因此
\[
 \eta'\sum_{p\le i<q} j_i
       \le\lambda\sum_{p\le i<q} B_i^\ell
                       +(V^\ell_q-W_q)-(V^\ell_p-W_p).
\]
端点差由 \(e_p+e_q\) 支付，正余项由 (F3) 支付，得 (F6)。这里用 \(\Phi(j)\le j/(1-32j/15)\)。

为明确端点开销，给出吸收过程。取任一剩余子段 \(I\)，令 \(I_r\) 为两端各删 \(r\) 点，\(M_r=\sum_{I_r}R_i^\circ\)。GEO (5)、(7) 和 (F5) 给
\[
 M_0\le C(1+k),\qquad
 \sum_{I_{r+D}} e_i\le C_1\big[M_r+2^{-D}(1+k)\big]\quad (D>d+2).
\]
这里 \(d\) 是 GEO (7) 的固定宽度，右外项和终端项按几何和计。若 \(I_{r+D+m}\) 非空，在 \(I_{r+D}\) 的左右各 \(m\) 点选 \(e_i\) 最小的 \(p,q\)。由 (F6)，固定足够大的 \(m\) 后
\[
 M_{r+D+m}\le C_2\sum_{i\in I}\tau_i
                 +\tfrac12 M_r+C_3\,2^{-D}(1+k).
\]
若删完则左端为零。取 \(D=d+10(k+1)\)，迭代 \(10(k+1)\) 次，再用一次误差和上端，得 \(r_*=O((1+k)^2)\) 使
\[
        \sum_{I_{r_*}}e_i\le C\left(\sum_{i\in I}\tau_i+e^{-2k}\right).
\]

由 (F5) 取 \(L=\max(0,C_0+k+1-l)\)，则 \(V_i\le L\) 且 \(\sup_{[1,4]^4}|f_i-V_i|\le 2 e_i\)，这里 \(f_i\) 指 GEO 的对数原迹。这是因为 \(V^s,V^\ell,W\) 与 \(Y_i\) 均在 GEO (7) 的误差内，所用系数为凸组合。删去 \(e_i>\eta_0 e^{-L}/8\) 的位置，其余每串用[整数段结论](../physical-affine102/PROOF.md) §4，\(V_i\) 的小负值可取零。在没有严格初值时，每串长度至多 \(C(1+L)\)。连同删去的两端和大跳，整段满足
\[
       b-a+1\le C(1+k)^2+
              C(1+k)e^L\sum_{a\le i<b}\tau_i .
\]
因为 \(L\le k+O(1)\)，\(e^{-2k}\) 的费用已经并入第一项。

乘 \(e^{-k}/(1+k)\) 后，第一项在 \(k\ge0,\ l,h\le C(1+k)\) 上可和。若 \(L>0\)，第二项至多 \(C e^{-l}\sum_{a\le i<b}\tau_i\)。固定 \(l\) 后，把所有 \(k,h\) 的内部步合并，因 \(T\) 两端都在同一单位区间，这些步的 \(\tau_i\) 总和至多一。\(L=0\) 的段逐段用 \(\sum_{a\le i<b}\tau_i\le1\) 即可。得到与前缀长度无关的上端，证明 (F1)。

## 4　限度和复算

* 这里只用两条真实矩形比、同一套三时长及四轴正组合。第二行另需 \(J_i\to0\) 或等价的 \(j_i\to0\)。既不要求首指数先验有界，也未给出实际运行的累计读数。
* 若仅有任意两列实数之差的有符号累计值，尾端可以低于旧纪录。例如两步 \(+r,-r\) 的末值恒为零，最大值为 \(r\)。这个例子只提醒 (F5) 及分段要求，未声称它来自 Wilson 表。
* [check.py](check.py) 用有理数展开 (F2)–(F4)、两行门槛及小费用余量。完整的上游正组合和谱多项式见[第 106 轮脚本](../physical-thermalflow106/check.py)。
