import numpy as np
import matplotlib.pyplot as plt
import plotly.graph_objects as go

def production_envelope(model, target_rxn, biomass_rxn, n_pts=20, plot=True):
    """Byproduct secretion envelope (mirrors RAVEN runProductionEnvelope).
    Returns (biomass_values, target_lower, target_upper)."""
    m = model.copy()
    m.objective = biomass_rxn
    growth_max = m.slim_optimize()
    m.objective_direction = 'min'
    growth_min = m.slim_optimize()

    biomass_values = np.linspace(growth_min, growth_max, n_pts)
    lower = np.full(n_pts, np.nan)
    upper = np.full(n_pts, np.nan)

    m.objective = target_rxn
    br = m.reactions.get_by_id(biomass_rxn)
    for i, bv in enumerate(biomass_values):
        br.bounds = (bv, bv)               # fix growth rate
        m.objective_direction = 'max'
        upper[i] = m.slim_optimize()
        m.objective_direction = 'min'
        lower[i] = m.slim_optimize()

    if plot:
        plt.figure(figsize=(6, 4))
        plt.plot(np.concatenate([biomass_values, biomass_values[::-1]]),
                 np.concatenate([upper, lower[::-1]]), 'b', linewidth=2)
        plt.xlabel('Growth rate (1/h)')
        plt.ylabel(target_rxn.replace('_', '-') + ' (mmol/gDW h)')
        plt.title('Production envelope')
        plt.tight_layout()
        plt.show()
    return biomass_values, lower, upper

def _rxn_range(model, rxn_id):
    """Feasible (min, max) flux of a reaction under the model's current bounds."""
    with model:                      # changes are reverted on exit
        model.objective = rxn_id
        model.objective_direction = 'max'
        hi = model.slim_optimize()
        model.objective_direction = 'min'
        lo = model.slim_optimize()
    return lo, hi

def production_envelope_3d(model, target_rxn, x_rxn, y_rxn,
                           n_x=20, n_y=20, x_range=None, y_range=None,
                           tol=1e-9, plot=True, show='both'):
    """3D production envelope: target flux as a function of two other fluxes.

    show: 'both', 'upper' or 'lower' surface.
    Returns (x_values, y_values, lower, upper); lower/upper have shape (n_y, n_x),
    with NaN where the (x, y) combination is infeasible.
    """
    if x_range is None:
        x_range = _rxn_range(model, x_rxn)
    if y_range is None:
        y_range = _rxn_range(model, y_rxn)

    xs = np.linspace(x_range[0], x_range[1], n_x)
    ys = np.linspace(y_range[0], y_range[1], n_y)
    upper = np.full((n_y, n_x), np.nan)
    lower = np.full((n_y, n_x), np.nan)

    with model:
        model.objective = target_rxn
        xr = model.reactions.get_by_id(x_rxn)
        yr = model.reactions.get_by_id(y_rxn)
        for j, yv in enumerate(ys):
            yr.bounds = (yv - tol, yv + tol)
            for i, xv in enumerate(xs):
                xr.bounds = (xv - tol, xv + tol)
                model.objective_direction = 'max'
                upper[j, i] = model.slim_optimize()   # NaN if infeasible
                model.objective_direction = 'min'
                lower[j, i] = model.slim_optimize()

    if plot:
        X, Y = np.meshgrid(xs, ys)
        fig = plt.figure(figsize=(8, 6))
        ax = fig.add_subplot(projection='3d')
        if show in ('both', 'upper'):
            ax.plot_surface(X, Y, upper, cmap='viridis', alpha=0.8)
        if show in ('both', 'lower'):
            ax.plot_surface(X, Y, lower, cmap='autumn', alpha=0.6)
        ax.set_xlabel(x_rxn.replace('_', '-') + ' (mmol/gDW h)')
        ax.set_ylabel(y_rxn.replace('_', '-') + ' (mmol/gDW h)')
        ax.set_zlabel(target_rxn.replace('_', '-') + ' (mmol/gDW h)')
        ax.set_title('3D production envelope')
        plt.tight_layout()
        plt.show()

    return xs, ys, lower, upper

def plot_envelope_3d_interactive(xs, ys, lower, upper,
                                 x_label='x', y_label='y', z_label='target',
                                 show='both', title='3D production envelope',
                                 save_html=None):
    """Interactive (drag/zoom/hover) version of the 3D production envelope.

    xs, ys, lower, upper : output of production_envelope_3d
    show      : 'both', 'upper' or 'lower'
    save_html : optional filename, e.g. 'envelope.html', for a standalone file
    """
    def hover(name):
        return (f'{x_label}: %{{x:.3f}}<br>{y_label}: %{{y:.3f}}<br>'
                f'{z_label}: %{{z:.3f}}<extra>{name}</extra>')

    fig = go.Figure()
    if show in ('both', 'upper'):
        fig.add_trace(go.Surface(x=xs, y=ys, z=upper, name='Upper bound',
                                 colorscale='Viridis', opacity=0.9,
                                 showscale=False, hovertemplate=hover('Upper')))
    if show in ('both', 'lower'):
        fig.add_trace(go.Surface(x=xs, y=ys, z=lower, name='Lower bound',
                                 colorscale='Oranges', opacity=0.7,
                                 showscale=False, hovertemplate=hover('Lower')))

    fig.update_layout(
        title=title,
        scene=dict(xaxis_title=x_label, yaxis_title=y_label, zaxis_title=z_label),
        height=650, margin=dict(l=0, r=0, t=40, b=0))

    if save_html:
        fig.write_html(save_html)
    fig.show()
    return fig
