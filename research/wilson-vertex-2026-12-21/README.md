# WS491–507 · 真实 Wilson 三阶顶角与零模的时间费用

2026-12-21 · **PROVED-DRAFT / CONDITIONAL** · 物理质量间隙仍为 **OPEN**

[正文](Wilson_Vertex_20261221.md) · [正文、附录和脚本固定快照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/18deae7d56f68c80417b4a2a07298965cad8f96a/research/wilson-vertex-2026-12-21) · [上轮 Ward](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/0c664f0ca296d01a14b5ba4f5b6dfcbe19002c1b/research/wilson-ward-2026-12-21) · [HF 原式](../wilson-filling-2026-12-21/Schur_Hessian.md)

## 给并行研究者的交接

本轮针对（433）经（463）与（479）仍允许的协变平行空间响应。先读正文第 1 节的限序与第 7 节的（507）。在大盒上，真实构型 Hessian 的时间费用有一部分必落在逐行 Ward 极小行的正交余项。对任意给定的四维物理方向，甚至逐个规模选取总体最弱方向，其响应份额也不能只有 $O(1/\beta)$。固定空间另走（506），没有把其常数带入大盒。

| 复核对象 | 推导位置 | 需要保留的条件 |
|---|---|---|
| （495）源外二槽方程，VE10 投影 | [VE](Vertex_equation.md) | 两份曲率漂移修正。起点换基前对三个自由颜色作联合 Haar 投影。物理轴投影与构型联络一般不交换 |
| （496）真实平坦顶角，径向系数从 $8/\pi^2$ 升至 $10/\pi^2$ | [VS](Vertex_symbol.md)、正文（497）–（500） | 双横向部分为 HS8 的三倍，非零动量特解本身不能代替真实响应。按有序边对和单位三球计 |
| （492）–（493）只收一个方向的位移平方 | [VJ](Vertex_strip.md) | 强方向界需 $\log(2+\beta)=o(R)$。单独时间的弱界及径向迹界用单点 Ward 去掉此条件 |
| （501）正交余项的时间矩 | [HC2–3](../wilson-ward-2026-12-21/Ward_capacity.md)、正文第 3 节 | 还需同层能嵌入常数倍 $\beta^{1/3}$ 的三维盒。只在完整行的原权下主张正交 |
| （494）总体 Gram 矩阵的最小本征值 | [VC4](Vertex_capacity.md)、[VD](Vertex_diagonal.md)、正文第 4–5 节 | 先取二阶矩再选全局偏振。物理旋度费用不加规范补项。两套对偶分别用频域及物理空间得到同一常数 |
| （506）固定空间的整圈偏离 | [VT](Vertex_toron.md)、[WT](../wilson-ward-2026-12-21/Ward_toron.md) | 同一平坦端片、固定空间、WT 源和增长条件。结论按实际响应平方加权，只要求时间窗平均。VT13–14 是另作的冻结对照 |
| （507）有限格 HF1 余量 | 正文第 7 节 | 原确定性时间乘子、同一后验和同一源。在 $R^3=o(W_0)$ 内有效，不能先取无速率极限再放大 |

**下一项可证伪任务。** 在符合（491）、（474）的同一指定源序列，若能为某个固定的非零 $\psi$ 证明 $\mathscr S_m(\Phi)=o(\log R/\beta)$，便直接与（507）矛盾。建议先将这个余量投回 $\delta_\rho(\phi h)$ 的远端正交分量和 $d(\phi h)$，检查上界是否真的独立。单靠（HF1）重写两项无法取得上界。另一入口是保留（503）中带符号的 $\langle\mathcal R_c,F\rangle$，查明两槽联络误差在低频是否相消，避免无条件损失 $R^3$。

**边界。** 本稿没有证明（70）自动给出短臂费用比较、带根作用输入或 $D_m$ 正比例。没有排除（426）超低谱支。对数费用除以 $\beta$ 仍可消失。阿贝尔对照中 $C(v)=0$，论证没有正的三阶主项。基于真实 Wilson 后验的 [WS451 例](../wilson-schur-2026-12-21/Wilson_Schur_20261221.md) 不能被误判成已排除，它不处在大盒方向界或固定空间的指定限序。冻结环绕算例也不排除中心扇区换向或稀少慢模。本文不作固定耦合或连续物理隙的断言。

## 复算记录

在 Python 3.12.16、NumPy 2.3.5、SciPy 1.17.0 运行。下方是从新目录重放同一组检查的路径，本地复算时各代脚本放在同一工作目录。

~~~bash
export OPENBLAS_NUM_THREADS=1
for script in verify_vertex_*.py verify_wilson_vertex.py \
  ../wilson-ward-2026-12-21/verify_ward_symmetric.py \
  ../wilson-ward-2026-12-21/verify_ward_gate.py \
  ../wilson-filling-2026-12-21/verify_schur_hessian.py
do
  python3 -B "$script" || exit 1
done
~~~

| 脚本 | 核查范围与本次结果 |
|---|---|
| [verify_vertex_equation.py](verify_vertex_equation.py) | 32 组双三球整系数四阶导数，完整 6×6 恒等式逐元相等 |
| [verify_vertex_symbol.py](verify_vertex_symbol.py) | 264 组直接四元数顶角差分和矩阵检查，顶角最大误差 $2.28\cdot10^{-10}$，另验 128 组角积分 |
| [verify_vertex_strip.py](verify_vertex_strip.py) | 128 个方向、调和多项式和 12288 次门幂检查 |
| [verify_vertex_diagonal.py](verify_vertex_diagonal.py) | 48 组源首矩和 48 组连续核变分，正则角积分最大误差 $3.56\cdot10^{-15}$。两内壳的系数比 0.99969、1.00116。全盒仍有大的截断常数 |
| [verify_vertex_toron.py](verify_vertex_toron.py) | 128 组 Taylor、512 组冻结符号与 11 组时间核对照 |
| [verify_wilson_vertex.py](verify_wilson_vertex.py) | 512 组方向与同向旋度，最大误差 $8.89\cdot10^{-15}$。六个正则参数的三球积分与闭式比较，最大误差 $3.34\cdot10^{-16}$ |

另重跑 HS、门截断和 HF 旧脚本，均通过。复算检验恒等式、截断和常数。没有抽样物理角带或验证整个后验极限，没有 Lean 核验或独立外部同行审稿。

## 围绕同一传递条件的五次回查

遵循[仓库研究入口](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c405a2a3e3aa0c7f2a4576520ba44f5e3c173ab3/AGENTS.md)。开工时[整合分支](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/539aeb5cf4480bf82a47393fb4cbb0ee3328f478/research/convergence-airy-gccr-20261206)与上轮记录的 SHA 相同。本轮沿用[前稿的公开版本范围卡](../wilson-filling-2026-12-21/README.md)，包括 OpenAI 381、Anthropic formal-math、DeepMind Aletheia 与社区校订的固定提交。只沿用其对形式化、方法参照和实际核验的区分，不将其作为数学结论或额外回合。下表为实际回查的原文部位及回到此问题后的工作，公开材料均不包含本稿的指定源估计。

| 障碍 | 读到的相关机制 | 回攻、证据和仍缺的条件 |
|---|---|---|
| WV1　逐行极小化丢失横向方程，直接交换两次构型导数会漏项 | [协变 Riesz 变换文稿](https://math.uni.lu/thalmaier/PREPRINTS/Covariant-Riesz-transform.pdf) 的加权形式导数交换式及 [Bauerschmidt–Bodineau](https://d-nb.info/1202686133/34) 式 2.50–51 的构型生成元与 Hessian 分解 | 对原三球推 VE1，真实漂移给两项修正，整数多项式逐元复核。VE2 用 Ward 完成纵向，不需规范逆。算子仍含构型微分 |
| WV2　HS8 在非零动量仍可任意调整双横向块 | [Capitani](https://arxiv.org/pdf/hep-lat/0211036) 式 5.25 的正弦、余弦相位 | VS 在测地平移标架计算一条常外腿的完整 Wilson 顶角，VS5 排除 HS8 作为该方程的特解。原面四元数直接核验。仍有未知的低频和调和余项 |
| WV3　时间权遗漏整个同层，直接求逆会误用未知边界值 | [Lüscher–Weisz](https://arxiv.org/pdf/hep-lat/9502017) 第 2.1 节的四维格核远场，[离散调和讲义](https://abel.math.harvard.edu/~ctm/home/text/class/harvard/101/22/html/www/papers/home/text/class/harvard/219/course/course.pdf) 的格 Laplacian 约定 | VJ 用窄条缺口、幂截断和截断基本解控制遗漏。另用（498）的单点 Ward 去掉弱结论的半径下限。得到（501），但导数下界尚未转给响应 |
| WV4　直接移除位移权损失 $R^2$，输出投影另损失一个平方根 | [Le Peutrec](https://www.math.sciences.univ-nantes.fr/~lepeutrec/fr/Recherche_files/Brascamp-Lieb-Bdy-2.pdf) 式 2.5–6 的 Bochner 与 Hodge 关系，回看 WV1 的逆算子配对 | VC 在有缓冲的同一构型谱上用预解交换子。VD 的紧支核与（503）–（505）的有权散度转回 Gram 矩阵。两种计算给相同系数。此结论不能代替固定空间估计 |
| WV5　固定空间零频沿时间时，中心背景的双横向项恰好消失 | [van Baal](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB307_274.pdf) 第 4 节按空间零频讨论有效 Hamiltonian | VT13 区分混合块与双横向。回到原后验用 VT3 的线性项分部、VT7 的非零频逆和 VT10 的块截断，得到（506）的正份额。与 WT 允许的窗口仍有量级差距 |

当前实际完成五项回查。以上为协作工作稿，只新增独立研究目录，未合并到主分支。
