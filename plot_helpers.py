def label_plot(ax, xlabel, ylabel, title=None):
    """Add the title, axis labels, legend and grid to one plot."""
    if title:
        ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.legend()
    ax.grid(True, alpha=0.3)
