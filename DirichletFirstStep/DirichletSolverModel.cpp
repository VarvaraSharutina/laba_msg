#include "DirichletSolverModel.hpp"

#include <QtMath>
#include <QTextStream>

DirichletSolverModel::DirichletSolverModel(QObject *parent)
    : QObject(parent),
    m_n(0),
    m_m(0),
    m_maxIter(10000),
    m_a(1.0),
    m_b(2.0),
    m_c(2.0),
    m_d(3.0),
    m_eps(1e-6)
{
    m_u = QVector<QVector<double>>();
    m_uExact = QVector<QVector<double>>();
}

void DirichletSolverModel::setup(int n, int m, double eps, int maxIter)
{
    m_n = n;
    m_m = m;
    m_eps = eps;
    m_maxIter = maxIter;

    m_h = (m_b - m_a) / m_n;
    m_k = (m_d - m_c) / m_m;

    m_u = QVector<QVector<double>>(m_n + 1, QVector<double>(m_m + 1, 0.0));
    m_uExact = QVector<QVector<double>>(m_n + 1, QVector<double>(m_m + 1, 0.0));

    initialize();
}

double DirichletSolverModel::f(double x, double y) const
{
    return -qExp(-x * y * y);
}

double DirichletSolverModel::fTest(double x, double y) const
{
    return M_PI*M_PI*(x*x + y*y) * qSin(M_PI * x * y);
}

double DirichletSolverModel::uStar(double x, double y) const
{
    return qSin(M_PI * x * y);
}

double DirichletSolverModel::mu1(double y) const
{
    return (y - 2.0) * (y - 3.0);
}

double DirichletSolverModel::mu2(double y) const
{
    return y * (y - 2.0) * (y - 3.0);
}

double DirichletSolverModel::mu3(double x) const
{
    return (x - 1.0) * (x - 2.0);
}

double DirichletSolverModel::mu4(double x) const
{
    return x * (x - 1.0) * (x - 2.0);
}

void DirichletSolverModel::initialize()
{
    // граничные условия — именно так, как было изначально
    for (int i = 0; i <= m_n; ++i)
    {
        double x = m_a + i * m_h;
        m_u[i][0]       = mu3(x);
        m_u[i][m_m]     = mu4(x);
        m_uExact[i][0]  = uStar(x, m_c);
        m_uExact[i][m_m]= uStar(x, m_d);
    }
    for (int j = 0; j <= m_m; ++j)
    {
        double y = m_c + j * m_k;
        m_u[0][j]       = mu1(y);
        m_u[m_n][j]     = mu2(y);
        m_uExact[0][j]  = uStar(m_a, y);
        m_uExact[m_n][j]= uStar(m_b, y);
    }
}

double QVectorDot(const QVector<double>& a, const QVector<double>& b)
{
    double sum = 0.0;
    for (int i = 0; i < a.size(); ++i)
        sum += a[i] * b[i];
    return sum;
}

void DirichletSolverModel::applyMatrix(const QVector<double>& u, QVector<double>& Au, int Nx, int Ny, double h2, double k2)
{
    double coeffX = 1.0 / h2;
    double coeffY = 1.0 / k2;
    double center = -2.0 * (coeffX + coeffY);

    for (int i = 0; i < Nx; ++i)
    {
        for (int j = 0; j < Ny; ++j)
        {
            int idx = i * Ny + j;
            double val = center * u[idx];

            if (i > 0)
                val += coeffX * u[(i - 1) * Ny + j];
            if (i < Nx - 1)
                val += coeffX * u[(i + 1) * Ny + j];
            if (j > 0)
                val += coeffY * u[i * Ny + (j - 1)];
            if (j < Ny - 1)
                val += coeffY * u[i * Ny + (j + 1)];

            Au[idx] = val;
        }
    }
}

void DirichletSolverModel::solveTestProblem()
{
    // Установка граничных условий
    for (int i = 0; i <= m_n; ++i)
    {
        double x = m_a + i * m_h;
        m_u[i][0]      = uStar(x, m_c);
        m_u[i][m_m]    = uStar(x, m_d);
    }
    for (int j = 0; j <= m_m; ++j)
    {
        double y = m_c + j * m_k;
        m_u[0][j]      = uStar(m_a, y);
        m_u[m_n][j]    = uStar(m_b, y);
    }

    // Начальное приближение: внутренние узлы = 0
    for (int i = 1; i < m_n; ++i)
        for (int j = 1; j < m_m; ++j)
            m_u[i][j] = 0.0;

    // Вычисляем точное решение
    for (int i = 0; i <= m_n; ++i)
        for (int j = 0; j <= m_m; ++j)
        {
            double x = m_a + i * m_h;
            double y = m_c + j * m_k;
            m_uExact[i][j] = uStar(x, y);
        }

    // Настройка сетки
    int Nx = m_n - 1;
    int Ny = m_m - 1;
    int N = Nx * Ny; // количество внутренних узлов

    double h2 = m_h * m_h;
    double k2 = m_k * m_k;

    // Вспомогательные векторы
    QVector<double> u(N, 0.0);       // решение в векторной форме
    QVector<double> u_prev(N, 0.0);  // предыдущее решение
    QVector<double> b(N, 0.0);       // правая часть
    QVector<double> r(N, 0.0);       // невязка
    QVector<double> p(N, 0.0);       // направление
    QVector<double> Ap(N, 0.0);      // результат применения A к p

    // Заполнение правой части b
    for (int i = 1; i < m_n; ++i)
    {
        for (int j = 1; j < m_m; ++j)
        {
            int idx = (i - 1) * Ny + (j - 1);
            double x = m_a + i * m_h;
            double y = m_c + j * m_k;
            double rhs = -fTest(x, y);

            // Влияние граничных условий
            if (i == 1)
                rhs -= m_u[i - 1][j] / h2;
            if (i == m_n - 1)
                rhs -= m_u[i + 1][j] / h2;
            if (j == 1)
                rhs -= m_u[i][j - 1] / k2;
            if (j == m_m - 1)
                rhs -= m_u[i][j + 1] / k2;

            b[idx] = rhs;
            r[idx] = b[idx];
            p[idx] = r[idx];
        }
    }

    int iter = 0;
    double rsold = QVectorDot(r, r);
    double maxDiff = 0.0;
    while (iter < m_maxIter)
    {
        u_prev = u;
        applyMatrix(p, Ap, Nx, Ny, h2, k2);
        double alpha = rsold / QVectorDot(p, Ap);

        for (int i = 0; i < N; ++i)
            u[i] += alpha * p[i];

        for (int i = 0; i < N; ++i)
            r[i] -= alpha * Ap[i];

        maxDiff = 0.0;
        for (int i = 0; i < N; ++i)
        {
            double diff = qAbs(u[i] - u_prev[i]);
            if (diff > maxDiff)
                maxDiff = diff;
        }

        double rsnew = QVectorDot(r, r);
        if (maxDiff < m_eps)
        {
            ++iter;
            break;
        }

        for (int i = 0; i < N; ++i)
            p[i] = r[i] + (rsnew / rsold) * p[i];

        rsold = rsnew;
        ++iter;
    }

    for (int i = 1; i < m_n; ++i)
        for (int j = 1; j < m_m; ++j)
        {
            int idx = (i - 1) * Ny + (j - 1);
            m_u[i][j] = u[idx];
        }

    m_lastIter = iter;
    m_lastResidual = maxDiff;
}

double DirichletSolverModel::computeInitialResidual(bool isTestTask) const
{
    double sumSquared = 0.0;
    int count = 0;
    for (int i = 1; i < m_n; ++i)
    {
        for (int j = 1; j < m_m; ++j)
        {
            double x = m_a + i * m_h;
            double y = m_c + j * m_k;

            double R = isTestTask ? -fTest(x, y) : f(x, y);

            sumSquared += R * R;
            count++;
        }
    }
    return std::sqrt(sumSquared);
}

double DirichletSolverModel::computeFinalResidual(bool isTestTask) const
{
    double sumSquared = 0.0;
    int count = 0;
    for (int i = 1; i < m_n; ++i) {
        for (int j = 1; j < m_m; ++j) {
            double x = m_a + i * m_h;
            double y = m_c + j * m_k;

            double laplace =
                (m_u[i+1][j] - 2*m_u[i][j] + m_u[i-1][j]) / (m_h * m_h) +
                (m_u[i][j+1] - 2*m_u[i][j] + m_u[i][j-1]) / (m_k * m_k);

            double rhs = isTestTask ? -fTest(x, y) : f(x, y);
            double R = laplace - rhs;

            sumSquared += R * R;
            count++;
        }
    }
    return std::sqrt(sumSquared);
}

void DirichletSolverModel::solveMainProblem()
{
    int Nx = m_n - 1;  // число внутренних точек по x
    int Ny = m_m - 1;  // число внутренних точек по y
    int N = Nx * Ny;

    double h2 = m_h * m_h;
    double k2 = m_k * m_k;

    // Преобразуем 2D-сетку внутренних узлов в 1D-вектор
    QVector<double> u(N, 0.0);      // начальное приближение (нулевое)
    QVector<double> u_prev(N, 0.0);  // предыдущее решение
    QVector<double> rhs(N);           // правая часть
    QVector<double> r(N);           // начальная невязка
    QVector<double> p(N);           // направление поиска
    QVector<double> Ap(N);          // A*p

    // Заполнение правой части f с учетом граничных условий
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            int idx = i * Ny + j;
            double x = m_a + (i + 1) * m_h;
            double y = m_c + (j + 1) * m_k;

            double fij = f(x, y);

            // Добавляем вклад от граничных условий
            if (i == 0)
                fij -= mu1(y) / h2;
            if (i == Nx - 1)
                fij -= mu2(y) / h2;
            if (j == 0)
                fij -= mu3(x) / k2;
            if (j == Ny - 1)
                fij -= mu4(x) / k2;

            rhs[idx] = fij;
        }
    }

    // r = f - A*u, но так как u = 0, то r = f
    r = rhs;
    p = r;

    double rsold = QVectorDot(r, r);
    int iter = 0;
    bool stop = false;
    double maxDiff = 0.0;
    while (!stop && iter < m_maxIter)
    {
        u_prev = u;
        applyMatrix(p, Ap, Nx, Ny, h2, k2);
        double alpha = rsold / QVectorDot(p, Ap);

        // u = u + alpha * p
        for (int i = 0; i < N; ++i)
            u[i] += alpha * p[i];

        // r = r - alpha * Ap
        for (int i = 0; i < N; ++i)
            r[i] -= alpha * Ap[i];

        double rsnew = QVectorDot(r, r);

        maxDiff = 0.0;
        for (int i = 0; i < N; ++i)
        {
            double diff = qAbs(u[i] - u_prev[i]);
            if (diff > maxDiff)
                maxDiff = diff;
        }

        if (maxDiff < m_eps)
        {
            ++iter;
            break;
        }

        // p = r + (rsnew / rsold) * p
        double beta = rsnew / rsold;
        for (int i = 0; i < N; ++i)
            p[i] = r[i] + beta * p[i];

        rsold = rsnew;
        ++iter;
    }

    // Переносим результат из 1D-вектора u обратно в m_u (2D)
    for (int i = 0; i < Nx; ++i) {
        for (int j = 0; j < Ny; ++j) {
            m_u[i + 1][j + 1] = u[i * Ny + j];
        }
    }

    m_lastIter = iter;
    m_lastResidual = maxDiff;
}


QVector<QVector<double>> DirichletSolverModel::error() const
{
    QVector<QVector<double>> diff(m_n + 1, QVector<double>(m_m + 1));
    for (int i = 0; i <= m_n; ++i)
    {
        for (int j = 0; j <= m_m; ++j)
        {
            diff[i][j] = qAbs(m_uExact[i][j] - m_u[i][j]);
        }
    }
    return diff;
}

double DirichletSolverModel::maxError() const
{
    double maxErr = 0.0;

    if (!m_u.isEmpty() && !m_uExact.isEmpty())
    {
        for (int i = 0; i <= m_n; ++i)
        {
            for (int j = 0; j <= m_m; ++j)
            {
                maxErr = qMax(maxErr, qAbs(m_u[i][j] - m_uExact[i][j]));
            }
        }
    }

    return maxErr;
}

const QVector<QVector<double>> &DirichletSolverModel::solution() const
{
    return m_u;
}

const QVector<QVector<double>> &DirichletSolverModel::exactSolution() const
{
    return m_uExact;
}

void DirichletSolverModel::initializeInterior()
{
    for (int i = 1; i < m_n; ++i)
    {
        double x = m_a + i * m_h;
        for (int j = 1; j < m_m; ++j)
        {
            double y = m_c + j * m_k;

            double left = mu1(y);
            double right = mu2(y);
            double bottom = mu3(x);
            double top = mu4(x);

            double tx = (x - m_a) / (m_b - m_a);
            double ty = (y - m_c) / (m_d - m_c);

            m_u[i][j] = (1 - tx) * left + tx * right + (1 - ty) * bottom + ty * top;
            m_u[i][j] /= 2.0;
        }
    }
}

QVector<QVector<double>> DirichletSolverModel::compareWithFinerGrid(int finerN, int finerM, double &eps2Out, double &finelast_Residual) const
{

    DirichletSolverModel fineModel;
    fineModel.setup(finerN, finerM, m_eps, m_maxIter);
    fineModel.solveMainProblem();
    finelast_Residual= fineModel.m_lastResidual;

    QVector<QVector<double>> fineU = fineModel.solution();
    double fineH = (m_b - m_a) / finerN;
    double fineK = (m_d - m_c) / finerM;

    QVector<QVector<double>> coarseVsFine(m_n + 1, QVector<double>(m_m + 1, 0.0));
    eps2Out = 0.0;

    for (int i = 0; i <= m_n; ++i)
    {
        for (int j = 0; j <= m_m; ++j)
        {
            double x = m_a + i * m_h;
            double y = m_c + j * m_k;

            int fi = static_cast<int>((x - m_a) / fineH);
            int fj = static_cast<int>((y - m_c) / fineK);

            if (fi >= finerN || fj >= finerM) continue;

            double dx = (x - (m_a + fi * fineH)) / fineH;
            double dy = (y - (m_c + fj * fineK)) / fineK;

            double v00 = fineU[fi][fj];
            double v10 = fineU[fi + 1][fj];
            double v01 = fineU[fi][fj + 1];
            double v11 = fineU[fi + 1][fj + 1];

            double interpVal = (1 - dx) * (1 - dy) * v00
                               + dx * (1 - dy) * v10
                               + (1 - dx) * dy * v01
                               + dx * dy * v11;

            double diff = qAbs(m_u[i][j] - interpVal);
            coarseVsFine[i][j] = diff;
            eps2Out = qMax(eps2Out, diff);
        }
    }

    return coarseVsFine;
}

DirichletSolverModel::HalfStepData DirichletSolverModel::getHalfStepData() const
{
    HalfStepData report;
    DirichletSolverModel fineModel;
    fineModel.setup(m_n * 2, m_m * 2, m_eps, m_maxIter);
    fineModel.solveMainProblem();

    report.iterations = fineModel.m_lastIter;
    report.initialResidual = fineModel.computeInitialResidual(false);
    report.finalResidual = fineModel.computeFinalResidual(false);
    report.achievedAccuracy = fineModel.m_lastResidual;

    return report;
}

DirichletSolverModel::ReportData DirichletSolverModel::generateReportData(bool isTestTask) const
{
    ReportData data;
    data.n = m_n;
    data.m = m_m;
    data.eps = m_eps;
    data.maxIter = m_maxIter;
    data.isTest = isTestTask;

    if (isTestTask)
        data.maxError = maxError();

    if (!isTestTask)
    {
        double eps2 = 0.0;
        double finelast_Residual=-1.0;
        compareWithFinerGrid(m_n * 2, m_m * 2, eps2, finelast_Residual);
        data.accuracy = eps2;
        data.finelast_Residual = finelast_Residual;

        HalfStepData halfStep = getHalfStepData();
        data.halfStepIterations = halfStep.iterations;
        data.halfStepInitialResidual = halfStep.initialResidual;
        data.halfStepFinalResidual = halfStep.finalResidual;
        data.halfStepAchievedEps = halfStep.achievedAccuracy;;
    }

    return data;
}

QString DirichletSolverModel::reportString(bool isTestTask) const
{
    ReportData data = generateReportData(isTestTask);

    QStringList lines;
    lines << (data.isTest ? "Справка по тестовой задаче:" : "Справка по основной задаче:");
    lines << "Применялся метод сопряженных градиентов (МСГ)";
    lines << "Начальное приближение: нулевое";
    lines << QString("Сетка: n = %1, m = %2").arg(data.n).arg(data.m);
    lines << QString("Количество итераций: %1").arg(m_lastIter);
    lines << QString("Точность метода: εмет = %1, максимум итераций: %2").arg(data.eps).arg(data.maxIter);
    lines << QString("Достигнутая точность метода: %1").arg(static_cast<double>(m_lastResidual), 0, 'e', 5);

    if (data.isTest && data.maxError >= 0)
    {
        lines << QString("Невязка СЛАУ на начальном приближении ||R(0)||₂: %1").arg(computeInitialResidual(true), 0, 'e', 3);
        lines << QString("СЛАУ решена с невязкой ||R(N)||₂: %1").arg(computeFinalResidual(true), 0, 'e', 3);
        lines << QString("Максимальная погрешность ε₁ = %1").arg(data.maxError, 0, 'e', 3);
        auto [xmax, ymax] = maxErrorPoint();
        lines << QString("Максимальное отклонение в точке: x = %1, y = %2").arg(xmax).arg(ymax);
    }

    if (!data.isTest && data.accuracy >= 0)
    {
        HalfStepData halfStep = getHalfStepData();
        lines << QString("Невязка СЛАУ на начальном приближении ||R(0)||₂: %1").arg(computeInitialResidual(false), 0, 'e', 3);
        lines << QString("СЛАУ решена с невязкой ||R(N)||₂: %1").arg(computeFinalResidual(false), 0, 'e', 3);
        lines << "\nДанные для сетки с половинным шагом:";
        lines << QString("Количество итераций: %1").arg(halfStep.iterations);
        lines << QString("Невязка СЛАУ на начальном приближении ||R(0)||₂: %1").arg(halfStep.initialResidual, 0, 'e', 3);
        lines << QString("СЛАУ решена с невязкой ||R(N)||₂: %1").arg(halfStep.finalResidual, 0, 'e', 3);
        lines << QString("Достигнутая точность метода с половинным шагом: %1").arg(static_cast<double>(data.finelast_Residual), 0, 'e', 5);
        lines << QString("Оценка точности ε₂ = max |v(x, y) − v₂(x, y)|  = %1").arg(data.accuracy, 0, 'e', 3);
        auto [xmax, ymax] = maxErrorPointCompare();
        lines << QString("Максимальное отклонение в точке: x = %1, y = %2").arg(xmax).arg(ymax);
    }

    return lines.join("\n");
}

QPair<double, double> DirichletSolverModel::maxErrorPointCompare() const
{
    DirichletSolverModel fineModel;
    fineModel.setup(m_n * 2, m_m * 2, m_eps, m_maxIter);
    fineModel.solveMainProblem();

    QVector<QVector<double>> fineU = fineModel.solution();

    double maxErr = 0.0;
    int maxI = 0, maxJ = 0;

    for (int i = 0; i <= m_n; ++i)
    {
        for (int j = 0; j <= m_m; ++j)
        {
            double diff = qAbs(m_u[i][j] - fineU[i * 2][j * 2]);
            if (diff > maxErr)
            {
                maxErr = diff;
                maxI = i;
                maxJ = j;
            }
        }
    }

    double x = m_a + maxI * m_h;
    double y = m_c + maxJ * m_k;
    return qMakePair(x, y);
}

QPair<double, double> DirichletSolverModel::maxErrorPoint() const
{
    double maxErr = 0.0;
    int maxI = 0, maxJ = 0;

    if(!m_u.isEmpty() && !m_uExact.isEmpty())
    {
        for (int i = 0; i <= m_n; ++i)
        {
            for (int j = 0; j <= m_m; ++j)
            {
                double err = qAbs(m_uExact[i][j] - m_u[i][j]);
                if (err > maxErr)
                {
                    maxErr = err;
                    maxI = i;
                    maxJ = j;
                }
            }
        }
    }

    double x = m_a + maxI * m_h;
    double y = m_c + maxJ * m_k;
    return qMakePair(x, y);
}

DirichletSolverModel::FinerGridResult DirichletSolverModel::computeFinerGridComparison() const
{
    DirichletSolverModel fineModel;
    fineModel.setup(m_n * 2, m_m * 2, m_eps, m_maxIter);
    fineModel.solveMainProblem();

    QVector<QVector<double>> v2Full = fineModel.solution();

    QVector<QVector<double>> v(m_n + 1, QVector<double>(m_m + 1));
    QVector<QVector<double>> diff(m_n + 1, QVector<double>(m_m + 1));

    for (int i = 0; i <= m_n; ++i)
    {
        for (int j = 0; j <= m_m; ++j)
        {
            v[i][j] = m_u[i][j];
            double v2value = v2Full[i * 2][j * 2];
            diff[i][j] = qAbs(v[i][j] - v2value);
        }
    }

    return { v, v2Full, diff };
}



