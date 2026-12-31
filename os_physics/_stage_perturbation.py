"""Local continuous response about one sampled carriage state."""

import numpy as np
from scipy.linalg import expm

from .stage_stack import _numbers, _spec


def response(spec, state, size, rates, increments, describe, centres, mass, controller=None, constraints=None):
    """Central differences on the same physical RHS used by the time marcher."""
    _spec(spec, set(), {"drives","difference_scale","sampled_at_tick","poles"}, "perturbation")
    scale = float(_numbers(spec.get("difference_scale",1.), (), "difference_scale"))
    drives = spec.get("drives",[])
    if scale <= 0 or not isinstance(drives, list) or not (drives or spec.get("poles")):
        raise ValueError("give positive difference_scale and perturbation drives or poles")
    if type(spec.get("poles",False)) is not bool:
        raise ValueError("poles requires a boolean")
    baseline = rates(state)
    width = len(state)
    matrix = np.zeros((width,width))
    mismatch = np.zeros(width)
    if controller is not None:
        period, delay, lag, requests, labels = controller
        feedback = np.zeros((len(labels),width))
        h = 1e-5*scale
        actuator = np.column_stack([(rates(state,servo_delta=v)-rates(state,servo_delta=-v))/(2*h)
                                    for v in h*np.eye(len(labels))])
    for i, h in enumerate(increments*scale):
        if not h:
            continue
        plus, minus = state.copy(), state.copy()
        plus[i] += h
        minus[i] -= h
        if not minus[i] < state[i] < plus[i]:
            raise ValueError("unresolved perturbation increment")
        a, b = rates(plus), rates(minus)
        matrix[:,i] = (a-b)/(plus[i]-minus[i])
        if controller is not None:
            feedback[:,i] = (requests(plus)-requests(minus))/(plus[i]-minus[i])
        # A large mismatch suggests local switching or cancellation.
        change = np.abs(a-baseline)+np.abs(b-baseline)
        ratio = np.abs((a-baseline)+(b-baseline))/(change+64*np.spacing(np.maximum(1.,abs(baseline))))
        mismatch[i] = np.max(ratio[increments>0])
    results = []
    for drive in drives:
        _spec(drive, set(), {"frequency_Hz","times_s","phase_s","initial","load_N_Nm","base_m_s2",
                             "angular_rad_s2","pivot_m","stage_W"}, "perturbation drive")
        initial = np.zeros(width)
        if "initial" in drive:
            if "times_s" not in drive:
                raise ValueError("initial perturbation needs times_s")
            _spec(drive["initial"],set(),{"pose_m_rad","velocity_m_rad_s"},"initial perturbation")
            for j, key in enumerate(("pose_m_rad","velocity_m_rad_s")):
                if key in drive["initial"]:
                    vector = _numbers(drive["initial"][key],(size//6,6),key).ravel()
                    if constraints is not None and np.any(abs(constraints @ vector) >
                                                         1e-12*(abs(constraints) @ abs(vector))):
                        raise ValueError("initial perturbation violates a sticking constraint")
                    initial[j*size:(j+1)*size] = vector
        phases = []
        if "phase_s" in drive:
            if np.ndim(drive["phase_s"]) != 1:
                raise ValueError("give one phase_s vector")
            if controller is None or "frequency_Hz" not in drive:
                raise ValueError("phase_s needs clocked harmonic response")
            phases = _numbers(drive["phase_s"],(len(drive["phase_s"]),),"phase_s")
            if not len(phases) or np.any(np.diff(phases)<=0) or min(phases)<0 or max(phases)>=period:
                raise ValueError("phase_s must increase within one clock period")
        forces = _numbers(drive.get("load_N_Nm",np.zeros((size//6,6))),
                          (size//6,6),"load_N_Nm").ravel()
        base = _numbers(drive.get("base_m_s2",[0.]*3),(3,),"base_m_s2")
        angular = _numbers(drive.get("angular_rad_s2",[0.]*3),(3,),"angular_rad_s2")
        pivot = _numbers(drive.get("pivot_m",[0.]*3),(3,),"pivot_m")
        support = np.column_stack((base+np.cross(angular,centres-pivot),
                                   np.broadcast_to(angular,centres.shape))).ravel()
        forces -= mass @ support
        power = float(_numbers(drive.get("stage_W",0.), (), "stage_W"))
        # Apply loads before the held-brake reaction solve. Use a symmetric
        # directional derivative so the input can also perturb brake heating.
        peak = np.max(abs(forces))
        epsilon = 1e-4*scale/(peak if peak else 1.)
        input_rate = (rates(state,epsilon*forces)-rates(state,-epsilon*forces))/(2*epsilon)
        if power:
            input_rate += power*(rates(state,heat=1.)-baseline)
        item = {}
        if controller is not None:
            loop = _Clock(matrix,actuator,feedback,input_rate,period,delay,lag,labels)
        if "frequency_Hz" in drive:
            f = float(_numbers(drive["frequency_Hz"],(),"frequency_Hz"))
            if f <= 0:
                raise ValueError("use positive perturbation frequency_Hz")
            omega = 2*np.pi*f
            operator = 1j*omega*np.eye(width)-matrix
            try:
                if controller is None:
                    phasor = np.linalg.solve(operator,input_rate)
                    acceleration = support-omega**2*phasor[:size]
                else:
                    (phasor, rate, held), samples = loop.harmonic(omega,phases)
                    if len(phases):
                        item["within_tick"] = []
                        for tau, (value, derivative, request) in zip(phases,samples):
                            accel = support*np.exp(1j*omega*tau)+derivative[size:2*size]
                            item["within_tick"].append(dict(
                                phase_s=float(tau),real=describe(value.real,accel.real),
                                imag=describe(value.imag,accel.imag),
                                held_real_N=request.real.tolist(),held_imag_N=request.imag.tolist()))
                    acceleration = support+rate[size:2*size]
                    item.update(held_real_N=held.real.tolist(),held_imag_N=held.imag.tolist())
            except np.linalg.LinAlgError as error:
                raise ValueError("unresolved perturbation resonance") from error
            item.update(frequency_Hz=f,real=describe(phasor.real,acceleration.real),
                        imag=describe(phasor.imag,acceleration.imag))
        if "times_s" in drive:
            if np.ndim(drive["times_s"]) != 1:
                raise ValueError("give one times_s vector")
            times = _numbers(drive["times_s"],(len(drive["times_s"]),),"times_s")
            if not len(times) or min(times)<0 or np.any(np.diff(times)<=0):
                raise ValueError("give increasing nonnegative perturbation times_s")
            augmented = np.zeros((width+1,width+1))
            augmented[:width,:width] = matrix
            augmented[:width,-1] = input_rate
            item["step"] = []
            for time in times:
                extra = {}
                if controller is None:
                    delta = expm(time*augmented)[:width] @ np.r_[initial,1.]
                    rate = matrix @ delta+input_rate
                else:
                    delta, rate, held = loop.step(time,initial)
                    extra["held_N"] = held.tolist()
                acceleration = support+rate[size:2*size]
                item["step"].append(dict(time_s=float(time), **extra, **describe(delta,acceleration)))
        if not item:
            raise ValueError("give frequency_Hz or times_s for perturbation")
        results.append(item)
    clock = {} if controller is None else dict(period_s=period,delay_steps=delay,
                                                extra_delay_s=lag,servo_order=labels)
    if spec.get("poles"):
        # Exclude passive ledgers and the imposed phase oscillator. Retain
        # neutral coordinates (including locked directions) without filtering.
        active = np.flatnonzero(increments)
        if controller is None:
            values = np.linalg.eigvals(matrix[np.ix_(active,active)])
            clock["poles"] = dict(real_per_s=values.real.tolist(),imag_per_s=values.imag.tolist(),
                                  max_real_per_s=float(values.real.max()))
        else:
            free_loop = _Clock(matrix,actuator,feedback,np.zeros(width),period,delay,lag,labels)
            active = np.r_[active,np.arange(width,free_loop.width-1)]
            values = np.linalg.eigvals(free_loop.cycle[np.ix_(active,active)])
            clock["poles"] = dict(real=values.real.tolist(),imag=values.imag.tolist(),
                                  spectral_radius=float(np.max(abs(values))))
    return dict(drives=results, difference_scale=scale, **clock,
                slope_mismatch=mismatch.tolist(), state_size=width)


class _Clock:
    """Map pre-latch plant, delayed samples, previous held force and drive."""
    def __init__(self, plant, actuator, feedback, drive, period, delay, lag, labels):
        n, m = len(plant), len(labels)
        self.n, self.m, self.period, self.lag = n, m, period, lag
        self.width = n+(delay+1)*m+1
        self.held = slice(-m-1,-1)
        # Free evolution between latch and delivery. Only the plant
        # and (for harmonic excitation) external phase evolve.
        self.flow = np.zeros((self.width,self.width))
        self.flow[:n,:n] = plant
        self.flow[:n,self.held] = actuator
        self.flow[:n,-1] = drive
        identity = np.eye(self.width)
        request = np.zeros((m,self.width))
        request[:,:n] = feedback
        self.deliver = identity.copy()
        self.deliver[self.held] = identity[n:n+m] if delay else request
        if delay:
            self.deliver[n:n+delay*m] = np.vstack((identity[n+m:n+delay*m],request))
        # The request is sampled before the lag, even if delivered late.
        self.cycle = self.transition(period)

    def transition(self, elapsed):
        if elapsed < self.lag:
            return expm(elapsed*self.flow)
        arrived = self.deliver.astype(self.flow.dtype)
        if self.lag:
            first = expm(self.lag*self.flow)
            arrived[:self.n] = first[:self.n]
            arrived[-1] = first[-1]
        return expm((elapsed-self.lag)*self.flow) @ arrived

    def read(self, vector):
        return vector[:self.n], (self.flow @ vector)[:self.n], vector[self.held]

    def harmonic(self, omega, phases):
        phase = np.exp(1j*omega*self.period)
        if abs(phase-1) < 1e-12:
            raise ValueError("drive aliases to DC at controller samples")
        self.flow = self.flow.astype(complex)
        self.flow[-1,-1] = 1j*omega
        cycle = self.transition(self.period)
        operator = phase*np.eye(self.width-1)-cycle[:-1,:-1]
        state = np.linalg.solve(operator,cycle[:-1,-1])
        origin = np.r_[state,1.]
        record = self.read(self.transition(0.) @ origin)
        samples = [self.read(self.transition(tau) @ origin) for tau in phases]
        self.flow = self.flow.real.copy()
        return record, samples

    def step(self, elapsed, state):
        count = int(np.floor(elapsed/self.period))
        offset = elapsed-count*self.period
        tolerance = 4*np.spacing(elapsed)
        if tolerance >= self.period:
            raise ValueError("unresolved perturbation clock")
        if self.period-offset <= tolerance:
            count, offset = count+1, 0.
        if abs(offset-self.lag) <= tolerance:
            offset = self.lag
        initial = np.zeros(self.width)
        initial[:self.n] = state
        initial[-1] = 1.
        tick = np.linalg.matrix_power(self.cycle,count) @ initial
        return self.read(self.transition(offset) @ tick)
