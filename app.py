"""
Main Dash Application
Learning project for Plotly-Dash dashboarding
"""

import pandas as pd
from dash import Dash, dcc, html
import plotly.express as px

# Load data
df = pd.read_csv('https://raw.githubusercontent.com/plotly/datasets/master/gapminderDataFiveYear.csv')

# Create Dash app
app = Dash(__name__)

# Create figure
fig = px.scatter(
    df, 
    x="gdpPercap", 
    y="lifeExp",
    size="pop", 
    color="continent", 
    hover_name="country",
    log_x=True, 
    size_max=60,
    animation_frame="year", 
    animation_group="country",
    title="Gapminder Data: GDP per Capita vs Life Expectancy"
)

# Define layout
app.layout = html.Div([
    html.H1("Gapminder Dashboard", style={"textAlign": "center", "marginBottom": 30}),
    dcc.Graph(figure=fig),
    html.Footer(
        "Interactive Dash visualization - GDP vs Life Expectancy",
        style={"textAlign": "center", "marginTop": 30, "color": "gray"}
    )
])

if __name__ == '__main__':
    app.run(debug=False)
