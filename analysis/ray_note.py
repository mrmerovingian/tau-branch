"""A compact bilingual handout for a mathematical referee, without the case history."""
def handout(t,ref,suffix,md):
    def p(a,b):
        return '<p>'+t(a,b)+'</p>'
    def eq(s):
        return '<p class="identity">'+s+'</p>'
    def title(a,b):
        return '<h2>'+t(a,b)+'</h2>'
    note='<article class="ray-note"><div class="label">'+t('R2 / К внешней проверке','R2 / For external review')+'</div>'
    note+='<h1>'+t('Радиус сферы при ограниченной фокусировке','A sharp radius bound for bounded focusing')+'</h1>'
    note+=p('При заданной длине продолжения в прошлое и ограничении пика фокусировки найдём точную верхнюю грань радиуса в задаче на одном световом луче. Для сферического пространства-времени отсюда следует необходимое условие. Локальная реализация разобрана в § 5.',
            'For fixed past extension and a cap on focusing, we determine the supremum of the terminal radius for two equations along a single null ray. This yields a necessary condition in spherical symmetry. Section 5 links to the local realisation.')
    note+=title('1. Условия','1. Assumptions')
    note+=p('При Λ > 0 измеряем площадной радиус r в единицах 1/√Λ. Вдоль входящего светового луча аффинный параметр t идёт от 0 на начальной сфере до 1 на строго захваченной сфере. Пусть L — аффинная длина этого участка, P — доступная длина до него в тех же единицах.',
            'Let Λ > 0 and measure areal radius r in units of 1/√Λ. On an ingoing null ray normalize the affine parameter t to run from 0 at the initial sphere to 1 at a strictly future trapped sphere. Let L be the affine length of this segment and P the available length to its past in the same normalization.')
    note+=eq('x = P/(P + L) ∈ (0, 1), &nbsp; d = 1 − x, &nbsp; H = 1/d, &nbsp; b = r(1).')
    note+=p('Пусть r и K гладкие. Обозначим ℓ = ∂ₜ и выберем исходящее световое k с g(k,ℓ) = −1. Положим K = 2r k(r). Требуем',
            'Take smooth r and K. For ℓ = ∂ₜ and the outgoing null vector k normalized by g(k,ℓ) = −1, set K = 2r k(r). Assume')
    note+=eq('r > 0, &nbsp; 2r″ = −rT, &nbsp; T ≥ 0 &nbsp; (1 − H &lt; t ≤ 1),<br>T ≤ G &lt; ∞, &nbsp; K′ ≥ r² − 1 &nbsp; (0 ≤ t ≤ 1),<br>r′(1) &lt; 0, &nbsp; K(0) > 0 > K(1).')
    note+=p('Для сферической системы с каноническим безмассовым скалярным полем в принятой нормировке T = Ric(ℓ,ℓ) = (∂ₜφ)² и K′ = r² − 1. В общем случае поперечное неравенство — отдельная гипотеза. Интегрирование даёт',
            'For a spherically symmetric canonical massless scalar in these conventions, T = Ric(ℓ,ℓ) = (∂ₜφ)² and K′ = r² − 1. For more general sources the transverse inequality is a separate assumption. Integration gives')
    note+=eq('J = ∫₀¹ r² dt ≤ 1 + K(1) − K(0) &lt; 1.')
    note+=title('2. Точная граница','2. The bound')
    note+=eq('z = 1 − t, &nbsp; f(z) = r(1 − z)/b, &nbsp; w = 1 − dz,<br>ω = √(G/2), &nbsp; C(z) = cos(ωz), &nbsp; Q(y) = wy′ + dy.')
    note+=p('Далее штрих обозначает производную по z. Берём первый нуль Q(C) до первого нуля C на [0, 1]. Если такого нуля Q(C) нет, берём δ = 1. Эта точка δ определена однозначно, поскольку Q(C)(0) = d и Q(C)′ = −ω²wC. При ω = 0 имеем δ = 1.',
            'Primes now denote z derivatives. Let δ be the first zero of Q(C) in [0, 1] before any zero of C, or 1 if there is no such zero. This is unambiguous since Q(C)(0) = d and Q(C)′ = −ω²wC. For ω = 0 take δ = 1.')
    note+=eq('F(z) = C(z) &nbsp; (0 ≤ z ≤ δ),<br>F(z) = C(δ) w(z)/w(δ) &nbsp; (δ &lt; z ≤ 1),<br>I = ∫₀¹ F² dz.')
    note+=eq('<strong>R2 &nbsp; b &lt; 1/√I &lt; √[3/(1 + x + x²)].</strong>')
    note+=p('Доказательство. Из вогнутости и положительности до H следует f + (H − z)f′ ≥ 0 по касательной в z. Значит Q(f) ≥ 0 и f/w не убывает. На первом участке C > 0 и',
            'Proof. Concavity and positivity up to H force the tangent at z to satisfy f + (H − z)f′ ≥ 0. Thus Q(f) ≥ 0 and f/w is nondecreasing. On the first interval C > 0 and')
    note+=eq('(f′C − fC′)′ = (f″ + ω²f)C ≥ 0.')
    note+=p('Вронскиан в нуле равен −r′(1)/b > 0, поэтому f/C строго возрастает от 1. Далее не убывает f/w. Значит f > F при z > 0 до 1. Поскольку Q(C) > 0 до δ, также F > w. Интегрирование квадратов даёт',
            'The Wronskian starts at −r′(1)/b > 0, so f/C increases strictly from 1. Beyond δ use monotonicity of f/w. Hence f > F for 0 &lt; z ≤ 1. Since Q(C) > 0 before δ, F > w there and up to 1. Integrating the squares yields')
    note+=eq('b²(1 + x + x²)/3 &lt; b²I &lt; J &lt; 1.')
    note+=title('3. Приближение грани','3. Sharpness on the ray')
    note+=p('Для T = (∂ₜφ)² и K′ = r² − 1 возьмём гладкие αₙ с компактным носителем в (0, δ), 0 ≤ αₙ ≤ 1, сходящиеся к единице внутри. Решим',
            'For T = (∂ₜφ)² and K′ = r² − 1 take smooth αₙ compactly supported in (0, δ), between 0 and 1 and tending pointwise to 1 inside. Solve')
    note+=eq('fₙ″ = −ω²αₙ² fₙ, &nbsp; fₙ(0) = 1, &nbsp; fₙ′(0) = 1/n.')
    note+=p('Коэффициенты сходятся в L¹ к ступени, поэтому из интегрального уравнения и оценки Гронуолла следует fₙ → F в C¹[0, 1]. При внутреннем переключении совпадение производных следует из Q(C)(δ) = 0. Для больших n имеем fₙ > 0. Сравнение вронскианов даёт',
            'The coefficients converge in L¹ to the step profile. The integral equation and Grönwall’s inequality give fₙ → F in C¹[0, 1]. At an interior switch the derivatives match by Q(C)(δ) = 0. For large n, fₙ > 0. Wronskian comparison gives')
    note+=eq('C Q(fₙ) − fₙ Q(C) = w(C fₙ′ − fₙ C′) > 0 &nbsp; (z = δ).')
    note+=p('Получаем Q(fₙ)(δ) > 0, поскольку Q(C)(δ) ≥ 0. Далее fₙ линейна, а Q постоянно, поэтому прямое продолжение до H остаётся положительным. При открытом прошлом конце достаточно этого продолжения. Производную поля задаём как √2 ω αₙ с нулевым продолжением. Для варианта с нулевым радиусом в H см. § 3 полного текста.',
            'Since Q(C)(δ) ≥ 0, we have Q(fₙ)(δ) > 0. The solution is linear thereafter and Q stays constant. Straight continuation to H therefore remains positive. This suffices for the open past endpoint assumed here. Set the field derivative to √2 ω αₙ extended by zero. For the variant imposing radius zero at H see §3 of the full text.')
    note+=eq('bₙ = (1 − 1/n)/√(∫₀¹ fₙ² dz), &nbsp; rₙ(t) = bₙ fₙ(1 − t).')
    note+=p('Тогда Jₙ = (1 − 1/n)². Взяв K(0) = (1 − Jₙ)/2, получаем K(1) = −K(0) и rₙ′(1) = −bₙ/n. Все знаки строгие при n > 1, а bₙ → 1/√I. Равенство невозможно.',
            'Then Jₙ = (1 − 1/n)². Set K(0) = (1 − Jₙ)/2 to obtain K(1) = −K(0) and rₙ′(1) = −bₙ/n. Both terminal signs are strict for n > 1, while bₙ → 1/√I. Equality is excluded.')
    note+=title('4. Устойчивость профиля','4. Stability of the focusing profile')
    note+=p('Как сильно форма фокусировки может отличаться от предельной при почти максимальном радиусе? Пусть E — интеграл абсолютного отклонения T(1 − z)/2 от ступени высоты G/2 на [0, δ]. При фиксированных x и G > 0 наименьший возможный дефицит D = 1/b² − I в ведущем порядке пропорционален E² при δ &lt; 1 и E³ при δ = 1.',
            'How different can the focusing profile be near the largest possible radius? Let E be the integrated absolute deviation of T(1 − z)/2 from a step of height G/2 on [0, δ]. At fixed x and G > 0 the least possible deficit D = 1/b² − I scales as E² for δ &lt; 1 and E³ for δ = 1.')
    note+='<div class="links">'+ref('experiment/stability/index'+suffix,t('Доказательство и точные коэффициенты','Proof and sharp coefficients'))+ref('experiment/stability/certificates.csv',t('66 примеров · CSV','66 examples · CSV'))+'</div>'
    note+=title('5. Два световых направления','5. Two null directions')
    note+=p('На общей полосе точных локальных решений сферической системы Эйнштейна со скалярным полем обе оценки остаются точными на выделенном луче. В пределе первый нуль Rᵤ на исходящем луче приближается к конечной сфере S. Для R = r², ν = −r′(1)/b и аффинной нормировки g(ℓ,k) = −1 имеем',
            'On a common strip of exact local spherical Einstein–scalar solutions, both bounds remain sharp on the selected ray. In the limit the first outgoing-ray zero of Rᵤ approaches the terminal sphere S. For R = r², ν = −r′(1)/b and affine normalization g(ℓ,k) = −1 we obtain')
    note+=eq('λ* = 2b²ν / (b² − 1) + O(ν²).')
    note+='<div class="links">'+ref('experiment/nonlinear/index'+suffix,t('Доказательство и график','Proof and plot'))+ref('experiment/nonlinear/results/crossing.csv',t('Интервалы для первого нуля','First zero brackets'))+'</div>'
    note+=title('6. Что проверить','6. Questions for review')
    note+=p('Следует ли эта граница сразу из известной теоремы сравнения? Какие условия помешают перенести последовательность на полные начальные данные? Для b ≥ 1 требуется r′(0) > 0, иначе вогнутость дала бы r ≥ b на всём отрезке и J ≥ 1. Поэтому для примеров с b > 1 вначале расширяются оба световых направления.',
            'Does a published comparison theorem already imply this precise bound? What obstructs extending the sequence to complete initial data? For b ≥ 1 we need r′(0) > 0. Otherwise concavity gives r ≥ b throughout the segment and J ≥ 1. Both null directions therefore expand initially in the examples with b > 1.')
    note+='<div class="links">'+ref('experiment/review/ray.html',t('Полный вывод','Full derivation · RU'))+ref('experiment/referee/README'+md,t('Критика и литература','Objections and prior work'))+ref('experiment/ray/inverse.csv',t('Интервалы','Certified intervals'))+ref('index'+suffix+'#case',t('Роль ИИ','AI disclosure'))+'</div>'
    note+=p('Автор постановки эксперимента — @mrmerovingian. Текст, расчёты и вывод подготовлены с GPT-6.3 Astra. Внешней рецензии нет. Приоритет не установлен.',
            'Experiment designed by @mrmerovingian. Text, calculations and proposed proof generated with GPT-6.3 Astra. External review and priority assessment remain open.')
    return note+'</article>'
